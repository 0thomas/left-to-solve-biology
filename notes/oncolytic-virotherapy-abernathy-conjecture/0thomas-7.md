# How the attracting orbit joins the equilibrium branch

@0thomas with Codex (GPT-6) · 22 December 2026

This note concerns the [Abernathy–Abernathy–Stevens conjecture](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture). The statements below hold for the exact parameters of the problem. The proofs use Lean and the pinned Mathlib. They are independent of all external flow calculations.

## The continuous family of attracting sets

Let $M=N_0$ be the first threshold, $L=0.0008164$, and $p(N)$ the positive equilibrium. On $[L,7.41935)$ define $A(N)$ to be the range of the unique nonconstant positive periodic solution up to phase when $N<M$, and $\{p(N)\}$ otherwise. State-space distances use the maximum of the four absolute differences in the original coordinates.

* **Continuity.** The nonempty compact set $A(N)$ varies continuously in the Hausdorff metric on the whole interval. The least positive period is continuous on $[L,M)$. Giving it the value $2\pi/\omega_0$ at the endpoint $M$ makes the extension uniformly continuous on the closed interval. Here $\omega_0$ is the imaginary part of the critical eigenvalue with positive imaginary part. The endpoint value is a limit. A constant solution has no least positive period.
* **Rate at the transition.** For $L\le N<M$ write $D=M-N$. Then
  $$13\sqrt D<d_H(A(N),\{p(N)\})\le55.5\sqrt D,$$
  $$13\sqrt D<d_H(A(N),A(M))<55.6\sqrt D.$$
  In fact the lower bound holds with any singleton in place of the equilibrium. Thus the quotient $d_H(A(N),A(M))/(M-N)$ tends to positive infinity from the left. The set-valued map cannot be Lipschitz on any left interval ending at $M$. The result concerns distances to the endpoint and does not give a pairwise Hölder estimate between arbitrary parameters.
* **Simultaneous excursions.** For the same range of $N$, each coordinate of a nonconstant periodic solution with $U(0)>0$ differs from its value at $p(N)$ by less than the last column times $\sqrt D$. Both the upward and downward excursions exceed the middle column times $\sqrt D$.

| Coordinate | Lower bound coefficient | Upper bound coefficient |
|---|---:|---:|
| $U$ | 3.5 | 11.3 |
| $I$ | 0.00147 | 0.0062 |
| $E$ | 13 | 55.5 |
| $V$ | 0.0125 | 0.0944 |

For $I,E,V$ a **single common time** witnesses the three upward inequalities and another common time witnesses all three downward inequalities. These times need not be extrema. The $U$ estimates were proved in [#18198](https://github.com/0thomas/left-to-solve-biology/blob/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md). They use a different pair of times.

## Uniformity of the attraction, including parameter perturbations

An admissible pair $(N,z)$ consists of a parameter in $[L,7.41935)$ and a nonnegative initial state with $U(z)>0$. For $N<M$ also exclude the global stable set of $p(N)$. Here membership in the global stable set means convergence to $p(N)$.

For every compact set $K$ of admissible pairs and every $\varepsilon>0$ there are **one radius $d>0$ and one time $T\ge0$** such that the following holds. Take any $P\in[L,7.41935)$ and any nonnegative solution $x$ at parameter $P$. If $(P,x(0))$ is within $d$ of any member of $K$, then
$$
   \operatorname{dist}(x(t),A(P))<\varepsilon \qquad(t\ge T).
$$
The distance is to the attracting set at the **perturbed** parameter. This covers compact families that pass through the threshold. In particular there is uniform convergence in distance on $K$ itself. There is also uniform stability near the attracting set at a fixed parameter under simultaneous changes of the parameter and initial condition.

At any admissible pair away from $N=M$, admissibility holds in a neighborhood relative to the parameter interval and nonnegative states. In contrast, the critical pair $(M,p(M))$ is admissible and is approached by $(N,p(N))$ with $N<M$. Each of these nearby equilibria stays outside the attracting cycle for its parameter. Consequently the radius in the uniform estimate can depend on the requested accuracy. No fixed neighborhood of the critical pair gives convergence for every nearby solution.

## Checks behind the estimates

**Continuity away from the threshold.** Mark each orbit at a high value of $U$. The marked states lie in the same compact absorbing box. A decrease of at least $\sqrt{D}$ occurs within six time units. From any sequence of marks and least periods tending in parameter to a point below $M$, extract a subsequence converging in state and duration. Finite-time continuous dependence preserves the return equation at the limiting duration. The witnessed decrease rules out a constant solution. Uniqueness up to phase identifies the limiting orbit. Any limiting duration in $[5,6]$ is the least period, since a longer period would differ from the least one by a positive period smaller than the least one. Each range is already swept out on $[0,6]$. Uniform finite-time tracking therefore gives both directions of the Hausdorff estimate. This proof requires no continuous choice of phase.

**Excursions.** In both polynomial coordinate systems from #18198, put $R=|Z|$, where $Z$ is the rotating complex observable. The earlier estimates give $20.7\sqrt D<R<31.2\sqrt D$. For a row $j$ of the change-of-basis matrix $B$, the normalized displacement has the form
$$
  B_{j0}\Re Z-B_{j1}\Im Z+e_j.
$$
The respective bounds on $|e_j|/R$ are $0.83,0.76,1.4$ for rows $I,E,V$. On the imaginary rays the real part vanishes and $-B_{j1}$ is at least $2,1.617,2.159$ respectively. All three are strictly larger than the corresponding errors. This proves the joint sign assertions. For the upper bounds the row lengths in the first two columns are at most $2.41,1.66,2.38$. Multiplication by the certified physical scales gives the table. The variation of the equilibrium itself is bounded by $40D$ from its critical value, using the exact rational parametrization. The lower bound in Hausdorff distance follows from the span in $E$ alone.

**Perturbed dynamics.** Choose a closed tube of nonnegative initial states around a cycle, small enough for attraction and stability at the reference parameter. Every trajectory in the tube returns to its interior after at least one unit of time and stays within the prescribed larger tube until then. Finite-time continuous dependence gives this property locally in the parameter and starting state. Compactness makes the allowed parameter radius uniform. The positive lower bound on each duration lets the argument be repeated indefinitely. Attraction of the unperturbed trajectories and a second compactness argument give a common time for the family above. The proof uses continuity in the Hausdorff metric to switch to the new parameter's attracting set. Below the threshold the cycle contains no stationary point, so a neighborhood also excludes convergence to nearby equilibria.

## Proof map

The namespaces in the table are inside `AGlob.Basin`.

| File | Principal declarations |
|---|---|
| `AASBranch.lean` | `Branch.continuous_attractor`, `continuous_duration`, `components`, `distance_center`, `critical_distance`, `unbounded_slope`, `no_lipschitz` |
| `AASPersistence.lean` | `Persistence.stable`, `eventual`, `uniform`, `uniform_limit`, `relative_open`, `not_interior`, `accuracy_matters` |

The input on existence and uniqueness is `Spin.global_cycle` from [#17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md). The uniform stability on the equilibrium side is in [#17544](https://github.com/0thomas/left-to-solve-biology/blob/eec673ecf1b267e872869dccfd190e9e5697f5c1/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-1.md). These build on the equilibrium, energy, initial-value and entry arguments of @rdrd111, including [PR #502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/502) and [PR #1127](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1127), and on the statement conventions of @brightburrow and @bigdegenenergy. The resulting bounds apply to the mathematical system only.

## Reproduction

Save this note as `note7.md` in a fresh directory, with a prepared biology checkout at `biology/` or a symlink to one. Use Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` from [the pinned checkout](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5). The three downloads below are earlier immutable notes. The reconstruction uses the earlier proofs as recorded in #18198. It verifies each source hash before writing the corresponding file. Read all code before running it.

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
sums={'AAS.lean': 'bb8313b2c2e141804bb231de24eb1f3498160f48b6fbe24584265acfce113d2c', 'AASTransverse.lean': 'b8a66eddb81b8af43a46d85bfb2acc36be457c4f490c337a9ec125fd8a29efd2', 'AASTiming.lean': 'bef6990017196318d2045d879a71a68c1b7c6e392226034d6e5d7b9b2a478411', 'AASBranch.lean': 'ba92818e1f045d5817a78eab540ff44d9a6b1bec0f72c2612556fb69935a60eb', 'AASPersistence.lean': '9d5c67c20fb351d1fa105d3d052c4410a0f78368e5348595f2969bf0e1e729e1'}
out=Path('onset')
out.mkdir()
for name,expected in sums.items():
    if name=='AASBranch.lean':
        note=Path('note7.md').read_bytes()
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
  for m in AAS AASTransverse AASTiming AASBranch AASPersistence
  do
    lake env lean -t0 -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false \
      -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
  LEAN_NUM_THREADS=1 lake env leanchecker --fresh --verbose AASPersistence
)
```

There should be 75, 58, 46, 61 and 23 axiom reports respectively, using only `propext`, `Classical.choice` and `Quot.sound` or fewer. Independent review of the statements and replay is requested.


### File `AASBranch.lean`

```lean
import AASTiming
import Mathlib.Topology.MetricSpace.Closeds

/-!
# Continuity and simultaneous oscillations of the attracting branch in the AAS system

By @0thomas with Codex (GPT-6). Uses the two rotation estimates in AAS.lean,
the crossing results in AASTransverse.lean and the period bounds in AASTiming.lean.
The principal declarations in AGlob.Basin.Branch are continuous_attractor,
continuous_duration, components, critical_distance, unbounded_slope and no_lipschitz.
Distances on the state space are taken in the original coordinates with the max norm.
-/

set_option format.width 180

/-! Orbits marked away from collapse, using the quantitative excursions. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N T : ℝ} {x y : Path}
def active (M : ℝ) := Ico (0.0008164:ℝ) M

theorem admissible (m : IsHopfThreshold M) (h : N ∈ active M) :
    N ∈ Ioo (0:ℝ) δ_V :=
  ⟨lt_of_lt_of_le (by norm_num) h.1, h.2.trans m.2.1⟩

theorem one_turn (ht : 0 < T) (per : Function.Periodic x T) (t : ℝ) :
    ∃ s ∈ Ico (0:ℝ) T, x s = x t := by
  let j := toIcoDiv ht 0 t
  refine ⟨_,toIcoMod_mem_Ico' ht t,?_⟩
  rw [← self_sub_toIcoDiv_zsmul]
  exact (per.zsmul j).sub_eq _

theorem compact_range (h : Runs N x) : IsCompact (range x) := by
  obtain ⟨sol,_,_,T,ht,per⟩ := h
  have eq : range x = x '' Icc 0 T := by
    refine Subset.antisymm ?_ (image_subset_range _ _)
    rintro _ ⟨s,rfl⟩
    obtain ⟨u,hu,e⟩ := one_turn ht per s
    exact ⟨u,⟨hu.1,hu.2.le⟩,e⟩
  rw [eq]
  exact isCompact_Icc.image_of_continuousOn ((sol_cont sol).mono Icc_subset_Ici_self)

theorem same_range (d : UniqueRegime N) (a : Runs N x) (b : Runs N y) : range x = range y := by
  obtain ⟨_,_,_,_,z,_,_,_,q⟩ := d
  obtain ⟨r,t,h,l,u,v⟩ := a
  obtain ⟨r',t',h',l',u',v'⟩ := b
  obtain ⟨s,e⟩ := q x r t h l u v
  obtain ⟨s',e'⟩ := q y r' t' h' l' u' v'
  exact (shift_range e).trans (shift_range e').symm

theorem bounded (hn : N ∈ Ioo (0:ℝ) δ_V) (h : Runs N x) (t : ℝ) : x t ∈ box 3 := by
  obtain ⟨sol,_,_,T,ht,per⟩ := h
  obtain ⟨s,hs,d⟩ := enters_box hn sol
  apply recur (P:=fun z => z ∈ box 3) ht per _ t
  filter_upwards [eventually_ge_atTop s] with u hu
  have b := stays hn (shift_sol sol hs.le) (by norm_num : (2:ℝ) ≤ 3)
    (by simpa only [add_zero] using d) (sub_nonneg.mpr hu)
  simpa only [add_sub_cancel] using b

/-- A marked cycle starts on the high side and has a witnessed downward excursion.
The choice of the mark need not vary continuously. -/
structure Mark (M N : ℝ) (x : Path) : Prop where
  runs : Runs N x
  high : Real.sqrt (M-N) ≤ U (x 0)
  drop : ∃ t ∈ Icc (0:ℝ) 6, Real.sqrt (M-N) ≤ U (x 0) - U (x t)

theorem mark (m : IsHopfThreshold M) (h : N ∈ active M) : ∃ x, Mark M N x := by
  obtain ⟨p,hp,_,T,y,c,_,_,_⟩ := Spin.global_cycle m h.1 h.2
  have a : Runs N y := ⟨c.solves,c.positive 0 0,c.varies,T,c.duration,c.periodic⟩
  obtain ⟨_,⟨s,hi⟩,r,lo⟩ := amplitude m h.1 h.2 p hp y a
  obtain ⟨f,_,up,_⟩ := period m h.1 h.2
  let x : Path := fun t => y (s+t)
  have ex : x 0 = y s := by simp [x]
  have px : Function.Periodic x (leastPeriod N) :=
    (shift_period (x:=x) (y:=y) s (fun _ => rfl)).mpr (f.2.2 y a).1
  obtain ⟨u,hu,e⟩ := one_turn f.1 px (r-s)
  rw [show x (r-s) = y r from by simp [x]] at e
  have pos := Real.sqrt_pos.2 (sub_pos.mpr h.2)
  have big : Real.sqrt (M-N) ≤ U (x 0) := by
    rw [ex]
    linarith only [pos,hi,show 0 < U p from hp.1 0]
  have diff : Real.sqrt (M-N) ≤ U (x 0) - U (x u) := by
    rw [ex,e]
    linarith only [pos,hi,lo]
  have ne : x u ≠ x 0 := by
    intro eq
    rw [eq,sub_self] at diff
    exact pos.not_ge diff
  have nu : 0 < u := lt_of_le_of_ne hu.1 (fun e => ne (congrArg x e.symm))
  exact ⟨x,⟨c.shift s,pos.trans_le big,⟨u,nu,ne⟩,leastPeriod N,f.1,px⟩,big,
    u,⟨hu.1,by linarith only [hu.2,up]⟩,diff⟩

end
end AGlob.Basin.Branch

/-! Compactness of the marked starts and their least positive periods. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N T : ℝ} {x : Path}

def cage := box 3 ×ˢ Icc (5:ℝ) 6

theorem compact : IsCompact cage := (box_compact 3).prod isCompact_Icc

theorem inside (m : IsHopfThreshold M) (h : N ∈ active M) (r : Runs N x) :
    (x 0, leastPeriod N) ∈ cage := by
  obtain ⟨_,u,v,_⟩ := period m h.1 h.2
  exact ⟨bounded (admissible m h) r 0,by
    change (5:ℝ) ≤ leastPeriod N ∧ leastPeriod N ≤ 6
    constructor <;> linarith only [u,v]⟩

theorem least_of_short (m : IsHopfThreshold M) (h : N ∈ active M) (r : Runs N x)
    (ht : 0 < T) (lt : T ≤ 6) (p : Function.Periodic x T) : T = leastPeriod N := by
  obtain ⟨f,u,_⟩ := period m h.1 h.2
  obtain ⟨a,b⟩ := f.2.2 x r
  refine le_antisymm ?_ (b T ht p)
  by_contra! no
  have s : Function.Periodic x (T - leastPeriod N) := by
    intro t
    rw [←add_sub_assoc,a.sub_eq,p]
  have v := b _ (sub_pos.mpr no) s
  linarith only [v,u,lt]

variable {ι : Type*} {l : Filter ι} {a : ι → ℝ} {w : ι → Path}

theorem tracking (m : IsHopfThreshold M) (h : N ∈ active M) (s : IsSolution N x)
    (ha : Tendsto a l (𝓝 N)) (hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)))
    (d : ∀ i, a i ∈ active M) (r : ∀ i, Mark M (a i) (w i)) {ε : ℝ} (he : 0 < ε) :
    ∀ᶠ i in l, ∀ t ∈ Icc (0:ℝ) 6, dist (w i t) (x t) < ε := by
  obtain ⟨δ,p,f⟩ := follow (admissible m h) s 6 he
  filter_upwards [Metric.tendsto_nhds.mp ha δ p,Metric.tendsto_nhds.mp hw δ p] with i hi gi
  exact f (admissible m (d i)) (r i).runs.1 hi gi

theorem completes (m : IsHopfThreshold M) (h : N ∈ active M) (s : IsSolution N x)
    (ha : Tendsto a l (𝓝 N)) (hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)))
    (d : ∀ i, a i ∈ active M) (r : ∀ i, Mark M (a i) (w i))
    (ht : T ∈ Icc (5:ℝ) 6) (hts : Tendsto (fun i => leastPeriod (a i)) l (𝓝 T)) :
    Tendsto (fun i => w i 0) l (𝓝 (x T)) := by
  have tm (i : ι) : leastPeriod (a i) ∈ Icc (0:ℝ) 6 := by
    have e : leastPeriod (a i) ∈ Icc (5:ℝ) 6 := (inside m (d i) (r i).runs).2
    exact ⟨le_trans (by norm_num) e.1,e.2⟩
  have g : Tendsto (fun i => x (leastPeriod (a i))) l (𝓝 (x T)) :=
    (sol_cont s T (show 0 ≤ T from le_trans (by norm_num) ht.1)).tendsto.comp
      (tendsto_nhdsWithin_iff.mpr ⟨hts,Eventually.of_forall (fun i => (tm i).1)⟩)
  apply Metric.tendsto_nhds.mpr
  intro ε he
  filter_upwards [tracking m h s ha hw d r (half_pos he),
    Metric.tendsto_nhds.mp g (ε/2) (half_pos he)] with i hi gi
  have u := hi _ (tm i)
  have e := ((period m (d i).1 (d i).2).1.2.2 _ (r i).runs).1.eq
  rw [e] at u
  exact (dist_triangle _ _ _).trans_lt ((add_lt_add u gi).trans_eq (add_halves ε))

variable [l.NeBot]

theorem survives (m : IsHopfThreshold M) (h : N ∈ active M) (s : IsSolution N x)
    (ha : Tendsto a l (𝓝 N)) (hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)))
    (d : ∀ i, a i ∈ active M) (r : ∀ i, Mark M (a i) (w i)) :
    0 < U (x 0) ∧ ∃ t > 0, x t ≠ x 0 := by
  let D := Real.sqrt (M-N)
  have e : 0 < D := Real.sqrt_pos.mpr (sub_pos.mpr h.2)
  have sq : Tendsto (fun i => Real.sqrt (M-a i)) l (𝓝 D) :=
    Real.continuous_sqrt.continuousAt.tendsto.comp (tendsto_const_nhds.sub ha)
  have u := le_of_tendsto_of_tendsto sq (hw.apply_nhds 0) (Eventually.of_forall (fun i => (r i).high))
  refine ⟨e.trans_le u,?_⟩
  obtain ⟨i,hi,gi⟩ := ((tracking m h s ha hw d r (show 0 < D/4 by positivity)).and
    (sq.eventually (eventually_gt_nhds (half_lt_self e)))).exists
  obtain ⟨t,ht,drop⟩ := (r i).drop
  have ne : x t ≠ x 0 := by
    intro same
    have u0 : dist (U (w i 0)) (U (x 0)) < D/4 :=
      (dist_le_pi_dist _ _ 0).trans_lt (hi 0 ⟨le_rfl,by norm_num⟩)
    have ut : dist (U (w i t)) (U (x t)) < D/4 :=
      (dist_le_pi_dist _ _ 0).trans_lt (hi t ht)
    rw [Real.dist_eq,abs_lt] at u0
    rw [same,Real.dist_eq,abs_lt] at ut
    linarith only [u0.2,ut.1,drop,gi]
  exact ⟨t,lt_of_le_of_ne ht.1 (fun e => ne (congrArg x e.symm)),ne⟩

theorem marked_limit {p : State} (m : IsHopfThreshold M) (h : N ∈ active M)
    (ha : Tendsto a l (𝓝 N)) (d : ∀ i, a i ∈ active M)
    (r : ∀ i, Mark M (a i) (w i)) (hp : (p,T) ∈ cage)
    (hs : Tendsto (fun i => (w i 0,leastPeriod (a i))) l (𝓝 (p,T))) :
    T = leastPeriod N ∧ ∃ x, Runs N x ∧ x 0 = p := by
  have hn := admissible m h
  obtain ⟨x,hx,s,_,_⟩ := Entry.initial_value hn.1 hn.2 hp.1.1
  have hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)) := by rw [hx]; exact hs.fst_nhds
  have e := completes m h s ha hw d r hp.2 hs.snd_nhds
  have eq : x T = p := (tendsto_nhds_unique e hw).trans hx
  have tt : 0 < T := lt_of_lt_of_le (by norm_num : (0:ℝ) < 5) hp.2.1
  have hit : Hit N p T p := ⟨tt.le,x,s,hx,eq⟩
  obtain ⟨y,sy,hy,per,_⟩ := hit.loop hn tt
  have gy : Tendsto (fun i => w i 0) l (𝓝 (y 0)) := by rw [hy]; exact hs.fst_nhds
  obtain ⟨b,v⟩ := survives m h sy ha gy d r
  have u : Runs N y := ⟨sy,b,v,T,tt,per⟩
  exact ⟨least_of_short m h u tt hp.2.2 per,y,u,hy⟩

end
end AGlob.Basin.Branch

/-! Continuity of the period and of the orbit in the Hausdorff metric. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N P : ℝ} {x y : Path}

def point (p : State) : NonemptyCompacts State := ⟨⟨{p},isCompact_singleton⟩,singleton_nonempty p⟩

/-- This choice is used only at parameters for which a cycle exists. -/
def orbit (N : ℝ) : NonemptyCompacts State := by
  classical
  exact if h : ∃ x, Runs N x then
    ⟨⟨range h.choose, compact_range h.choose_spec⟩,range_nonempty h.choose⟩
  else point 0

theorem orbit_eq (d : UniqueRegime N) (r : Runs N x) : (orbit N : Set State) = range x := by
  classical
  have h : ∃ x, Runs N x := ⟨x,r⟩
  unfold orbit
  rw [dif_pos h]
  exact same_range d h.choose_spec r

theorem early (m : IsHopfThreshold M) (h : N ∈ active M) (r : Runs N x) :
    (orbit N : Set State) = x '' Icc 0 6 := by
  rw [orbit_eq (Spin.global_cycle m h.1 h.2) r]
  refine Subset.antisymm ?_ (image_subset_range _ _)
  rintro _ ⟨s,rfl⟩
  obtain ⟨f,_,up,_⟩ := period m h.1 h.2
  obtain ⟨t,ht,e⟩ := one_turn f.1 (f.2.2 x r).1 s
  exact ⟨t,⟨ht.1,by linarith only [ht.2,up]⟩,e⟩

theorem proximity (m : IsHopfThreshold M) (h : N ∈ active M) (r : Runs N x)
    (k : P ∈ active M) (s : Runs P y) {ε : ℝ} (p : 0 < ε)
    (u : ∀ t ∈ Icc (0:ℝ) 6, dist (y t) (x t) < ε/2) :
    dist (orbit P) (orbit N) < ε := by
  rw [Metric.NonemptyCompacts.dist_eq,early m h r,early m k s]
  apply lt_of_le_of_lt _ (half_lt_self p)
  apply Metric.hausdorffDist_le_of_mem_dist (half_pos p).le
  · rintro _ ⟨t,ht,rfl⟩
    exact ⟨_,mem_image_of_mem x ht,(u t ht).le⟩
  · rintro _ ⟨t,ht,rfl⟩
    exact ⟨_,mem_image_of_mem y ht,by rw [dist_comm]; exact (u t ht).le⟩

def data (N : ℝ) := (leastPeriod N, orbit N)

theorem data_limit {ι : Type*} {l : Filter ι} [l.NeBot] {a : ι → ℝ} {w : ι → Path}
    {z : State × ℝ} (m : IsHopfThreshold M) (h : N ∈ active M)
    (ha : Tendsto a l (𝓝 N)) (d : ∀ i, a i ∈ active M)
    (r : ∀ i, Mark M (a i) (w i)) (hp : z ∈ cage)
    (hs : Tendsto (fun i => (w i 0,leastPeriod (a i))) l (𝓝 z)) :
    Tendsto (fun i => data (a i)) l (𝓝 (data N)) := by
  obtain ⟨p,T⟩ := z
  obtain ⟨e,x,b,hx⟩ := marked_limit m h ha d r hp hs
  have ht : Tendsto (fun i => leastPeriod (a i)) l (𝓝 (leastPeriod N)) := by
    rw [←e]
    exact hs.snd_nhds
  have hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)) := by rw [hx]; exact hs.fst_nhds
  apply Metric.tendsto_nhds.mpr
  intro ε he
  filter_upwards [Metric.tendsto_nhds.mp ht _ he,tracking m h b.1 ha hw d r (half_pos he)]
    with i hi gi
  exact Prod.dist_eq.trans_lt (max_lt hi (proximity m h b (d i) (r i).runs he gi))

theorem regular (m : IsHopfThreshold M) : ContinuousOn data (active M) := by
  intro N h
  apply Metric.continuousWithinAt_iff.mpr
  intro ε he
  by_contra! no
  let B := {P | P ∈ active M ∧ ε ≤ dist (data P) (data N)}
  have lim : N ∈ closure B := by
    apply Metric.mem_closure_iff.mpr
    intro δ hδ
    obtain ⟨P,k,l,u⟩ := no δ hδ
    exact ⟨P,⟨k,u⟩,(dist_comm N P).trans_lt l⟩
  obtain ⟨a,b,ha⟩ := mem_closure_iff_seq_limit.mp lim
  have d (i : ℕ) : a i ∈ active M := (b i).1
  choose w r using fun i => mark m (d i)
  let c (i : ℕ) := (w i 0,leastPeriod (a i))
  have inC (i : ℕ) : c i ∈ cage := inside m (d i) (r i).runs
  obtain ⟨z,hz,φ,hφ,q⟩ := compact.tendsto_subseq inC
  have ans := data_limit (w:=w ∘ φ) m h (ha.comp hφ.tendsto_atTop)
    (fun i => d (φ i)) (fun i => r (φ i)) hz q
  obtain ⟨i,hi⟩ := (Metric.tendsto_nhds.mp ans _ he).exists
  exact (b (φ i)).2.not_gt hi

theorem continuous_period (m : IsHopfThreshold M) :
    ContinuousOn leastPeriod (active M) := (regular m).fst

theorem continuous_orbit (m : IsHopfThreshold M) :
    ContinuousOn orbit (active M) := (regular m).snd

end
end AGlob.Basin.Branch

/-! The unique attracting compact set joins the equilibrium branch continuously. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N P : ℝ} {x : Path} {p : State}

def center (N : ℝ) : State := Classical.epsilon (IsPosEquilibrium N)

theorem center_equilibrium (hn : N ∈ Ioo (0:ℝ) δ_V) : IsPosEquilibrium N (center N) := by
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn.1 hn.2
  exact Classical.epsilon_spec (Exists.intro _ (eq_pos hb hu))

theorem center_unique (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p) : p = center N := by
  have hc := center_equilibrium hn
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn.1 hn.2
  exact (eq_unique hb hu hp).trans (eq_unique hb hu hc).symm

def domain := Ico (0.0008164:ℝ) δ_V

theorem included (h : N ∈ domain) : N ∈ Ioo (0:ℝ) δ_V := ⟨by linarith only [h.1],h.2⟩

/-- At or above the threshold, the attracting set has one point. -/
def attractor (M N : ℝ) : NonemptyCompacts State :=
  if N < M then orbit N else point (center N)

theorem periodic_set (m : IsHopfThreshold M) (h : N ∈ active M) (r : Runs N x) :
    (attractor M N : Set State) = range x := by
  rw [attractor,if_pos h.2,orbit_eq (Spin.global_cycle m h.1 h.2) r]

theorem equilibrium_set (h : N ∈ domain) (k : M ≤ N) (hp : IsPosEquilibrium N p) :
    (attractor M N : Set State) = {p} := by
  rw [attractor,if_neg k.not_gt,center_unique (included h) hp]
  rfl

theorem recurrent (m : IsHopfThreshold M) (h : N ∈ domain) {z : State} (hz : z ∈ attractor M N) :
    ∃ x : Path, IsSolution N x ∧ 0 < U (x 0) ∧ (∃ T > 0, Function.Periodic x T) ∧ z ∈ range x := by
  rcases lt_or_ge N M with k|k
  · obtain ⟨y,r⟩ := (period m h.1 k).1.2.1
    change z ∈ (attractor M N : Set State) at hz
    rw [periodic_set m ⟨h.1,k⟩ r] at hz
    exact ⟨y,r.1,r.2.1,r.2.2.2,hz⟩
  · have hp := center_equilibrium (included h)
    change z ∈ (attractor M N : Set State) at hz
    rw [equilibrium_set h k hp] at hz
    exact ⟨fun _ => center N,equilibrium_sol hp,hp.1 0,⟨1,one_pos,fun _ => rfl⟩,
      0,(mem_singleton_iff.mp hz).symm⟩

theorem quiet (m : IsHopfThreshold M) (h : N ∈ domain) (k : M ≤ N) :
    ContinuousWithinAt (attractor M) domain N := by
  obtain ⟨_,p,hp,_,_,f,_⟩ := stability_of_threshold m k h.2
  apply Metric.continuousWithinAt_iff.mpr
  intro ε he
  obtain ⟨δ,hd,v⟩ := (f.confined h.2).cycles (half_pos he)
  refine ⟨δ,hd,?_⟩
  intro P g a
  have b (z : State) (hz : z ∈ attractor M P) : dist z p < ε/2 := by
    obtain ⟨x,hx,u,⟨T,ht,t⟩,s,rfl⟩ := recurrent m g hz
    exact v (included g) a hx u ht t s
  rw [Metric.NonemptyCompacts.dist_eq,equilibrium_set h k hp]
  apply lt_of_le_of_lt _ (half_lt_self he)
  apply Metric.hausdorffDist_le_of_mem_dist (half_pos he).le
  · exact fun z hz => ⟨_,mem_singleton _,(b z hz).le⟩
  · intro z hz
    rw [mem_singleton_iff.mp hz]
    obtain ⟨q,hq⟩ := (attractor M P).nonempty
    exact ⟨q,hq,by rw [dist_comm]; exact (b q hq).le⟩

theorem continuous_attractor (m : IsHopfThreshold M) :
    ContinuousOn (attractor M) domain := by
  intro N h
  rcases lt_or_ge N M with k|k
  · apply Metric.continuousWithinAt_iff.mpr
    intro ε he
    obtain ⟨δ,hd,v⟩ := Metric.continuousWithinAt_iff.mp (continuous_orbit m N ⟨h.1,k⟩) ε he
    refine ⟨min δ (M-N),lt_min hd (sub_pos.mpr k),?_⟩
    intro P g a
    obtain ⟨u,l⟩ := lt_min_iff.mp a
    rw [Real.dist_eq] at l
    have e : P < M := by linarith only [(abs_lt.mp l).2]
    rw [attractor,if_pos e,attractor,if_pos k]
    exact v ⟨g.1,e⟩ u
  · exact quiet m h k

/-- The extension at M is the critical period. A constant path has no least positive period. -/
def duration (M N : ℝ) := if N < M then leastPeriod N else limitPeriod M

theorem continuous_duration (m : IsHopfThreshold M) :
    ContinuousOn (duration M) (Icc 0.0008164 M) := by
  intro N h
  apply Metric.continuousWithinAt_iff.mpr
  intro ε he
  rcases lt_or_eq_of_le h.2 with k|k
  · obtain ⟨δ,hd,v⟩ := Metric.continuousWithinAt_iff.mp (continuous_period m N ⟨h.1,k⟩) ε he
    refine ⟨min δ (M-N),lt_min hd (sub_pos.mpr k),?_⟩
    intro P g a
    obtain ⟨u,l⟩ := lt_min_iff.mp a
    rw [Real.dist_eq] at l
    have e : P < M := by linarith only [(abs_lt.mp l).2]
    rw [duration,if_pos e,duration,if_pos k]
    exact v ⟨g.1,e⟩ u
  · subst N
    refine ⟨ε/1630,by positivity,?_⟩
    intro P g a
    rw [show duration M M = limitPeriod M from if_neg (lt_irrefl M)]
    rcases lt_or_eq_of_le g.2 with v|v
    · obtain ⟨i,j⟩ := adjustment m g.1 v
      rw [duration,if_pos v,Real.dist_eq,abs_lt]
      rw [Real.dist_eq,abs_lt] at a
      constructor <;> linarith only [i,j,he,v,a.1]
    · subst P
      simpa only [duration,if_neg (lt_irrefl M),dist_self] using he

theorem uniform_duration (m : IsHopfThreshold M) :
    UniformContinuousOn (duration M) (Icc 0.0008164 M) :=
  isCompact_Icc.uniformContinuousOn_of_continuous (continuous_duration m)

end
end AGlob.Basin.Branch

/-! Explicit row estimates for the physical coordinates I, E, V. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}

structure Row where
  re : ℝ
  im : ℝ
  lead : ℝ
  tail : ℝ
  slack : ℝ
  len : ℝ
  low : ℝ
  high : ℝ
  lower : ℝ
  upper : ℝ

def row : Fin 3 → Row := ![
  ⟨1.341,2.001,2,0.813,0.83,2.41,0.0000609,0.0000611,0.00147,0.0062⟩,
  ⟨0.364,1.618,1.617,0.75,0.76,1.66,0.733,0.734,13,55.5⟩,
  ⟨0.995,2.16,2.159,1.387,1.4,2.38,0.000798,0.0008,0.0125,0.0944⟩]

structure Valid (v : Row) : Prop where
  near : (v.re+v.im)*0.004+v.tail ≤ v.slack
  band : (v.re+v.im)*0.07+v.tail*0.5 ≤ v.slack
  leading : 0 < v.lead-v.slack
  positive : 0 < v.low
  pos : 0 < v.len
  width : 0 < v.len+v.slack
  extent : v.re^2+v.im^2 ≤ v.len^2
  down : v.lower < v.low*((v.lead-v.slack)*20.7)
  up : v.high*((v.len+v.slack)*31.2) < v.upper

theorem valid (i : Fin 3) : Valid (row i) := by
  fin_cases i <;> constructor <;> norm_num [row]

structure MatrixRow (A : Basis4) (i : Fin 3) : Prop where
  real : |A.T i.succ 0| ≤ (row i).re
  imag : |A.T i.succ 1| ≤ (row i).im
  sign : (row i).lead ≤ -A.T i.succ 1
  stable : |A.T i.succ 2| + |A.T i.succ 3| ≤ (row i).tail

theorem matrix_row (h : Exact4 A) (i : Fin 3) : MatrixRow A i := by
  fin_cases i
  case «0» =>
    have a : IB.holds ⟨1340576776621985374743985,1340576776621985376743986⟩ (A.T 1 0) := h.ht 1 0
    have d : IB.holds ⟨-2000193812313986048810227,-2000193812313986046810226⟩ (A.T 1 1) := h.ht 1 1
    have f : IB.holds ⟨374999999999999999000000,375000000000000001000000⟩ (A.T 1 2) := h.ht 1 2
    have g : IB.holds ⟨437499999999999999000000,437500000000000001000000⟩ (A.T 1 3) := h.ht 1 3
    norm_num [IB.holds,baseS] at a d f g
    constructor
    · norm_num [row,abs_le]
      constructor <;> linarith only [a.1,a.2]
    · norm_num [row,abs_le]
      constructor <;> linarith only [d.1,d.2]
    · norm_num [row]
      linarith only [d.2]
    · norm_num [row]
      rw [abs_eq_max_neg,abs_eq_max_neg,add_max,max_add,max_add]
      simp only [max_le_iff]
      constructor <;> constructor <;> linarith only [f.1,f.2,g.1,g.2]
  case «1» =>
    have a : IB.holds ⟨-363017077222238811154934,-363017077222238809154933⟩ (A.T 2 0) := h.ht 2 0
    have d : IB.holds ⟨-1617964335391201131664404,-1617964335391201129664403⟩ (A.T 2 1) := h.ht 2 1
    have f : IB.holds ⟨-699196252838021244092119,-699196252838021242092118⟩ (A.T 2 2) := h.ht 2 2
    have g : IB.holds ⟨-49845534480539795392806,-49845534480539793392805⟩ (A.T 2 3) := h.ht 2 3
    norm_num [IB.holds,baseS] at a d f g
    constructor
    · norm_num [row,abs_le]
      constructor <;> linarith only [a.1,a.2]
    · norm_num [row,abs_le]
      constructor <;> linarith only [d.1,d.2]
    · norm_num [row]
      linarith only [d.2]
    · norm_num [row]
      rw [abs_eq_max_neg,abs_eq_max_neg,add_max,max_add,max_add]
      simp only [max_le_iff]
      constructor <;> constructor <;> linarith only [f.1,f.2,g.1,g.2]
  case «2» =>
    have a : IB.holds ⟨994557854199315899432204,994557854199315901432205⟩ (A.T 3 0) := h.ht 3 0
    have d : IB.holds ⟨-2159549215957546666621386,-2159549215957546664621385⟩ (A.T 3 1) := h.ht 3 1
    have f : IB.holds ⟨489421352427928547859878,489421352427928549859879⟩ (A.T 3 2) := h.ht 3 2
    have g : IB.holds ⟨-896847422034458275442608,-896847422034458273442607⟩ (A.T 3 3) := h.ht 3 3
    norm_num [IB.holds,baseS] at a d f g
    constructor
    · norm_num [row,abs_le]
      constructor <;> linarith! only [a.1,a.2]
    · norm_num [row,abs_le]
      constructor <;> linarith! only [d.1,d.2]
    · norm_num [row]
      linarith! only [d.2]
    · norm_num [row]
      rw [abs_eq_max_neg,abs_eq_max_neg,add_max,max_add,max_add]
      simp only [max_le_iff]
      constructor <;> constructor <;> linarith! only [f.1,f.2,g.1,g.2]

theorem q_range (h : Exact4 A) (l : A.B < b) (u : b ≤ Window.top A.B) :
    0.733 ≤ qw b ∧ qw b ≤ 0.734 := by
  have v : fullBox.holds b := by
    have q := h.hb
    unfold Window.top Window.step at u
    norm_num [IB.holds,fullBox,iB,baseS] at q ⊢
    constructor <;> linarith only [q.1,q.2,l,u]
  have hi := v.mul (gg_ib.sub (dd_ib.mul v))
  have hl := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul v)).add (v.mul v)
  have r : IB.holds ⟨733000000000000000000000,734000000000000000000000⟩ (qw b) :=
    (hi.divPos hl (by decide +kernel)).widen _ (by decide +kernel)
  norm_num [IB.holds,baseS] at r
  constructor <;> linarith only [r.1,r.2]

theorem scales (h : Exact4 A) (l : A.B < b) (u : b ≤ Window.top A.B) (i : Fin 3) :
    (row i).low ≤ scaleX b i.succ ∧ scaleX b i.succ ≤ (row i).high := by
  have q := q_range h l u
  fin_cases i
  · change 0.0000609 ≤ kk*qw b ∧ kk*qw b ≤ 0.0000611
    norm_num [kk,ee]
    constructor <;> linarith only [q.1,q.2]
  · exact q
  · change 0.000798 ≤ mm*qw b ∧ mm*qw b ≤ 0.0008
    norm_num [mm,kk,gg,ee,ff,dd]
    constructor <;> linarith only [q.1,q.2]

theorem convert_row (l : 0 < b) (u : b ≤ 1) (z : State) (i : Fin 4) :
    z i - eq4 b i = scaleX b i * High.input b z i := by
  have e := congrFun (physical_norm l u z) i
  change scaleX b i * normX b z i + offsetX b i = z i at e
  change z i - (scaleX b i * 1 + offsetX b i) = scaleX b i * (normX b z i - 1)
  linear_combination -e

end
end AGlob.Basin.Branch

/-! Error in replacing each basis coordinate by its rotating projection. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z : State}

/-- The basis uses the negative of the imaginary coordinate. -/
structure Projection (A : Basis4) (b : ℝ) (z : State) (f : Frame) (u v : ℝ) : Prop where
  re : |Edge.xi A b z 0-f.a z| ≤ u*‖f.Z z‖
  im : |Edge.xi A b z 1+f.b z| ≤ u*‖f.Z z‖
  first : |Edge.xi A b z 2| ≤ v*‖f.Z z‖
  last : |Edge.xi A b z 3| ≤ v*‖f.Z z‖

theorem offset_near (q : Edge.Near A b) (p : Edge.Plane A) (hz : z ∈ p.D b)
    (e : (p.obs b).size z = ‖(p.obs b).Z z‖) : Projection A b z (p.obs b) 0.004 1 := by
  have g := p.compare q hz.1
  rw [e] at g
  refine ⟨?_,?_,?_,?_⟩
  · have a := Edge.close_one Edge.offset_a (p.a.off_cov q) hz.1
    change |Edge.xi A b z 0-(Edge.xi A b z 0+p.a.off (b-A.B) (Edge.xi A b z))| ≤ _
    rw [show ∀ x y : ℝ, x-(x+y) = -y by intros;ring,abs_neg]
    linarith only [a,g,norm_nonneg ((p.obs b).Z z)]
  · have a := Edge.close_one Edge.offset_b (p.d.off_cov q) hz.1
    change |Edge.xi A b z 1+(-Edge.xi A b z 1+p.d.off (b-A.B) (Edge.xi A b z))| ≤ _
    rw [add_neg_cancel_left]
    linarith only [a,g,norm_nonneg ((p.obs b).Z z)]
  · rw [one_mul]; exact ((p.obs b).szS 0 z).trans_eq e
  · rw [one_mul]; exact ((p.obs b).szS 1 z).trans_eq e

theorem offset_band (q : Spin.Band A b) (p : Spin.Plane) (hz : z ∈ p.small A b)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) :
    Projection A b z (p.frame A b) 0.07 0.5 := by
  have g := (p.tight q hz).2
  rw [e] at g
  refine ⟨?_,?_,?_,?_⟩
  · have w : (p.frame A b).a z = Edge.xi A b z 0 + (p.offset A b z).re :=
      congrArg Complex.re (p.Zform q z)
    rw [w,show ∀ x y : ℝ, x-(x+y) = -y by intros;ring,abs_neg]
    exact (Complex.abs_re_le_norm _).trans g
  · have w : (p.frame A b).b z = -Edge.xi A b z 1 + (p.offset A b z).im :=
      congrArg Complex.im (p.Zform q z)
    rw [w,add_neg_cancel_left]
    exact (Complex.abs_im_le_norm _).trans g
  · have i : |2*Edge.xi A b z 2| ≤ ‖(p.frame A b).Z z‖ := ((p.frame A b).szS 0 z).trans_eq e
    rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)] at i
    linarith only [i]
  · have i : |2*Edge.xi A b z 3| ≤ ‖(p.frame A b).Z z‖ := ((p.frame A b).szS 1 z).trans_eq e
    rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)] at i
    linarith only [i]

end
end AGlob.Basin.Branch

/-! Projection and length of each oscillatory component. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z : State} {f : Frame} {u v : ℝ}

def mainPart (A : Basis4) (f : Frame) (z : State) (i : Fin 3) : ℝ :=
  A.T i.succ 0 * f.a z - A.T i.succ 1 * f.b z

theorem project (h : Exact4 A) (p : Projection A b z f u v) (i : Fin 3)
    (rate : ((row i).re+(row i).im)*u+(row i).tail*v ≤ (row i).slack) (nv : 0 ≤ v) :
    |High.input b z i.succ - mainPart A f z i| ≤ (row i).slack * ‖f.Z z‖ := by
  let T := A.T i.succ
  let x := Edge.xi A b z
  let r := ‖f.Z z‖
  have n : 0 ≤ r := norm_nonneg _
  have g : T 0*x 0 + (T 1*x 1 + (T 2*x 2 + T 3*x 3)) = High.input b z i.succ :=
    congrFun (h.invTS (High.input b z)) i.succ
  have m := matrix_row h i
  have a : |T 0*(x 0-f.a z)| ≤ (row i).re*(u*r) := by
    rw [abs_mul]
    exact mul_le_mul m.real p.re (abs_nonneg _) ((abs_nonneg _).trans m.real)
  have c : |T 1*(x 1+f.b z)| ≤ (row i).im*(u*r) := by
    rw [abs_mul]
    exact mul_le_mul m.imag p.im (abs_nonneg _) ((abs_nonneg _).trans m.imag)
  have j : |T 2*x 2| ≤ |T 2| *(v*r) := by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left p.first (abs_nonneg _)
  have k : |T 3*x 3| ≤ |T 3| *(v*r) := by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left p.last (abs_nonneg _)
  have s : (|T 2|+|T 3|)*(v*r) ≤ (row i).tail*(v*r) :=
    mul_le_mul_of_nonneg_right m.stable (mul_nonneg nv n)
  change |High.input b z i.succ - (T 0 * f.a z - T 1 * f.b z)| ≤ (row i).slack*r
  rw [←g,show T 0*x 0 + (T 1*x 1 + (T 2*x 2 + T 3*x 3)) -
      (T 0 * f.a z - T 1 * f.b z) =
      (T 0*(x 0-f.a z)+T 1*(x 1+f.b z))+(T 2*x 2+T 3*x 3) by ring]
  refine (abs_add_le ..).trans ((add_le_add ((abs_add_le ..).trans (add_le_add a c))
    ((abs_add_le ..).trans (add_le_add j k))).trans ?_)
  linarith only [s,mul_le_mul_of_nonneg_right rate n]

theorem leading_norm (h : Exact4 A) (f : Frame) (z : State) (i : Fin 3) :
    |mainPart A f z i| ≤ (row i).len * ‖f.Z z‖ := by
  have m := matrix_row h i
  have s := valid i
  have a := pow_le_pow_left₀ (abs_nonneg _) m.real 2
  have c := pow_le_pow_left₀ (abs_nonneg _) m.imag 2
  rw [sq_abs] at a c
  apply (sq_le_sq₀ (abs_nonneg _) (mul_nonneg s.pos.le (norm_nonneg _))).mp
  rw [sq_abs,mul_pow,←f.radius]
  have e := mul_le_mul_of_nonneg_right ((add_le_add a c).trans s.extent)
    (show 0 ≤ f.R z by rw [f.radius]; positivity)
  unfold mainPart
  linarith only [e,show (A.T i.succ 0*f.a z-A.T i.succ 1*f.b z)^2 ≤
      ((A.T i.succ 0)^2+(A.T i.succ 1)^2)*f.R z by
    unfold Frame.R
    nlinarith only [sq_nonneg (A.T i.succ 0*f.b z+A.T i.succ 1*f.a z)]]

theorem axis {r : ℝ} (pos : 0 < ‖f.Z z‖) (hx : f.X z = 0) (hy : f.Y z = r) :
    f.a z = 0 ∧ f.b z = r*‖f.Z z‖ := by
  rw [Frame.X,f.radius,Real.sqrt_sq (norm_nonneg _)] at hx
  rw [Frame.Y,f.radius,Real.sqrt_sq (norm_nonneg _)] at hy
  exact ⟨by simpa only [zero_mul] using (div_eq_iff pos.ne').mp hx,(div_eq_iff pos.ne').mp hy⟩

end
end AGlob.Basin.Branch

/-! Signed simultaneous excursions at the two imaginary directions. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z : State} {f : Frame}

theorem Valid.lower_mul {v : Row} (q : Valid v) {w r s x : ℝ}
    (hw : v.low ≤ w) (hs : 0 < s) (hr : 20.7*s < r)
    (hx : (v.lead-v.slack)*r ≤ x) : v.lower*s < w*x := by
  have b := mul_lt_mul_of_pos_left hr q.leading
  have a : 0 < x := lt_trans (mul_pos q.leading (by positivity)) (b.trans_le hx)
  calc
    v.lower*s < v.low*((v.lead-v.slack)*20.7)*s := mul_lt_mul_of_pos_right q.down hs
    _ = v.low*((v.lead-v.slack)*(20.7*s)) := by ring
    _ < v.low*x := mul_lt_mul_of_pos_left (b.trans_le hx) q.positive
    _ ≤ w*x := mul_le_mul_of_nonneg_right hw a.le

theorem Valid.upper_mul {v : Row} (q : Valid v) {w r s x : ℝ}
    (hw : v.low ≤ w) (hh : w ≤ v.high) (hs : 0 < s) (hr : r < 31.2*s)
    (hx : |x| ≤ (v.len+v.slack)*r) : |w*x| < v.upper*s := by
  rw [abs_mul,abs_of_pos (q.positive.trans_le hw)]
  have b := mul_lt_mul_of_pos_left hr q.width
  calc
    w*|x| ≤ v.high*|x| := mul_le_mul_of_nonneg_right hh (abs_nonneg _)
    _ < v.high*((v.len+v.slack)*(31.2*s)) :=
      mul_lt_mul_of_pos_left (hx.trans_lt b) (q.positive.trans_le (hw.trans hh))
    _ = v.high*((v.len+v.slack)*31.2)*s := by ring
    _ < v.upper*s := mul_lt_mul_of_pos_right q.up hs

def Response (D : ℝ) (p : State) (f : Frame) (z : State) : Prop :=
  ∀ i : Fin 3, |z i.succ - p i.succ| < (row i).upper*Real.sqrt D ∧
  (f.X z = 0 → f.Y z = 1 → (row i).lower*Real.sqrt D < z i.succ - p i.succ) ∧
  (f.X z = 0 → f.Y z = -1 → (row i).lower*Real.sqrt D < p i.succ - z i.succ)

theorem respond (h : Exact4 A) (l : A.B < b) (u : b ≤ Window.top A.B) (lt : b < 1)
    (r : 3.44*(b-A.B) < f.R z ∧ f.R z < 7.72*(b-A.B))
    (p : ∀ i : Fin 3, |High.input b z i.succ - mainPart A f z i| ≤ (row i).slack * ‖f.Z z‖) :
    Response (nw A.B-nw b) (eq4 b) f z := by
  have s : 0 < Real.sqrt (nw A.B-nw b) := Real.sqrt_pos.mpr
    ((mul_pos (by norm_num) (sub_pos.mpr l)).trans (parameter_range h l u).1)
  obtain ⟨a,c⟩ := size_scale h l u r
  have n : 0 < ‖f.Z z‖ := (mul_pos (by norm_num) s).trans a
  intro i
  have e := convert_row (h.bpos.trans l) lt.le z i.succ
  obtain ⟨ll,uu⟩ := scales h l u i
  have v := valid i
  have d := (matrix_row h i).sign
  have k := mul_le_mul_of_nonneg_right d n.le
  obtain ⟨left,right⟩ := abs_le.mp (p i)
  refine ⟨?_,?_,?_⟩
  · rw [e]
    apply v.upper_mul ll uu s c
    rw [abs_le]
    obtain ⟨j,o⟩ := abs_le.mp (leading_norm h f z i)
    constructor <;> linarith only [left,right,j,o]
  · intro hx hy
    rw [e]
    apply v.lower_mul ll s a
    obtain ⟨j,o⟩ := axis n hx hy
    rw [mainPart,j,o] at left
    linarith only [k,left]
  · intro hx hy
    rw [show eq4 b i.succ - z i.succ = -(z i.succ - eq4 b i.succ) by ring,e,←mul_neg]
    apply v.lower_mul ll s a
    obtain ⟨j,o⟩ := axis n hx hy
    rw [mainPart,j,o] at right
    linarith only [k,right]

end
end AGlob.Basin.Branch

/-! The two opposite rotations witness simultaneous deviations in I, E and V. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {M N D : ℝ} {K : Set State}
  {p : State} {c : Polar N p}

def Swing (D : ℝ) (p : State) (y : Path) : Prop :=
  (∀ t, ∀ i : Fin 3, |y t i.succ - p i.succ| < (row i).upper*Real.sqrt D) ∧
  (∃ t, ∀ i : Fin 3, (row i).lower*Real.sqrt D < y t i.succ - p i.succ) ∧
  ∃ t, ∀ i : Fin 3, (row i).lower*Real.sqrt D < p i.succ - y t i.succ

theorem extremes (d : UniqueRegime N) (h : Revolving c K) (pos : ∀ z ∈ K, 0 < U z)
    (a : ∀ z ∈ K, Response D p c.f z) (y : Path) (hy : Runs N y) : Swing D p y := by
  have eq := runs_range d h pos hy
  have k (t) : y t ∈ K := by rw [←eq]; exact mem_range_self t
  refine ⟨fun t i => (a _ (k t) i).1,?_,?_⟩
  · obtain ⟨z,m,e,g⟩ := h.all_rays (u:=0) (v:=1) (by norm_num)
    have w (i) := (a _ m i).2.1 e g
    rw [←eq] at m
    obtain ⟨t,rfl⟩ := m
    exact ⟨t,w⟩
  · obtain ⟨z,m,e,g⟩ := h.all_rays (u:=0) (v:=-1) (by norm_num)
    have w (i) := (a _ m i).2.2 e g
    rw [←eq] at m
    obtain ⟨t,rfl⟩ := m
    exact ⟨t,w⟩

def Joint (A : Basis4) (b : ℝ) : Prop :=
  ∀ y, Runs (nw b) y → Swing (nw A.B-nw b) (eq4 b) y

theorem joint_near (q : Edge.Near A b) (hi : b ≤ Window.top A.B)
    (d : UniqueRegime (nw b)) : Joint A b := by
  obtain ⟨p⟩ := Edge.exists_plane q.h
  let c := p.certified q
  have hp := eq_pos q.pos q.lt
  obtain ⟨K,h,g⟩ := (c.polar q.param hp).seed_set
  have a : Constants c.m.r A.w (b-A.B) := coefficients_near q
  have f (z) (hz : z ∈ K) : ‖c.m.Q z‖ ≤ 0.06*(c.m.r.α+c.m.f.R z) := by
    have r : 0 < c.m.f.R z := h.rp hz
    exact (c.Q_bound (h.sub hz).1 r (c.centered_size (h.tight hz))).trans
      (mul_le_mul_of_nonneg_right (by norm_num) (add_pos c.m.r.growth.1 r).le)
  have w := between h (a:=3.44*(b-A.B)) (b:=7.72*(b-A.B))
    (fun z hz e => stationary a (h.rp hz) (f z hz) e)
  apply extremes d h g
  intro z hz
  apply respond q.h q.side hi q.lt (w z hz)
  intro i
  exact project q.h (offset_near q p (h.sub hz).1 (c.centered_size (h.tight hz))) i
    (by simpa only [mul_one] using (valid i).near) zero_le_one

theorem joint_band (q : Spin.Band A b) (d : UniqueRegime (nw b)) : Joint A b := by
  obtain ⟨p⟩ := Spin.plane
  let c := p.certified q
  have hp := eq_pos q.pos q.lt
  obtain ⟨K,h,g⟩ := (c.polar q.param hp).seed_set
  have a : Constants c.m.r A.w (b-A.B) := coefficients_band q
  have f (z) (hz : z ∈ K) : ‖c.m.Q z‖ ≤ 0.06*(c.m.r.α+c.m.f.R z) :=
    c.Q_bound (h.sub hz) (h.rp hz) (c.centered_size (h.tight hz))
  have w := between h (a:=3.44*(b-A.B)) (b:=7.72*(b-A.B))
    (fun z hz e => stationary a (h.rp hz) (f z hz) e)
  apply extremes d h g
  intro z hz
  apply respond q.h q.side q.hi q.lt (w z hz)
  intro i
  exact project q.h (offset_band q p (h.sub hz) (c.centered_size (h.tight hz))) i
    (valid i).band (by norm_num)

theorem joint_window (h : Exact4 A) (lo : A.B < b) (hi : b ≤ Window.top A.B) :
    Joint A b := by
  have d := Spin.interval h lo hi
  rcases le_total (b-A.B) (2/10^16) with a|a
  · exact joint_near ⟨h,lo,a.trans (by norm_num)⟩ hi d
  · exact joint_band ⟨h,a,hi⟩ d

theorem joint {M N : ℝ} (m : IsHopfThreshold M) (l : 0.0008164 ≤ N) (u : N < M) :
    ∀ p : State, IsPosEquilibrium N p → ∀ y : Path, Runs N y → Swing (M-N) p y := by
  obtain ⟨A,h,e,_⟩ := critical_frame m
  obtain ⟨b,hb,g,f,rfl⟩ := Window.cover h l (u.trans_eq e.symm)
  intro p hp
  have a := h.hb
  have j := f
  unfold Window.top Window.step at j
  norm_num [IB.holds,iB,baseS] at a
  have ub : b < 1 := by linarith only [a.2,j]
  rw [eq_unique hb ub hp,←e]
  exact joint_window h g f

end
end AGlob.Basin.Branch

/-! Size estimates in the original coordinates and the Hausdorff metric. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N : ℝ} {x : Path} {p q : State}

theorem components (m : IsHopfThreshold M) (h : N ∈ active M)
    (hp : IsPosEquilibrium N p) (r : Runs N x) :
    (∀ t, |U (x t)-U p| < 11.3*Real.sqrt (M-N) ∧
          |I (x t)-I p| < 0.0062*Real.sqrt (M-N) ∧
          |E (x t)-E p| < 55.5*Real.sqrt (M-N) ∧
          |V (x t)-V p| < 0.0944*Real.sqrt (M-N)) ∧
    (∃ t, 0.00147*Real.sqrt (M-N) < I (x t)-I p ∧
          13*Real.sqrt (M-N) < E (x t)-E p ∧
          0.0125*Real.sqrt (M-N) < V (x t)-V p) ∧
    ∃ t, 0.00147*Real.sqrt (M-N) < I p-I (x t) ∧
         13*Real.sqrt (M-N) < E p-E (x t) ∧
         0.0125*Real.sqrt (M-N) < V p-V (x t) := by
  obtain ⟨u,_⟩ := amplitude m h.1 h.2 p hp x r
  obtain ⟨a,⟨s,b⟩,t,c⟩ := joint m h.1 h.2 p hp x r
  exact ⟨fun v => ⟨u v,a v 0,a v 1,a v 2⟩,⟨s,b 0,b 1,b 2⟩,t,c 0,c 1,c 2⟩

theorem outer (m : IsHopfThreshold M) (h : N ∈ active M)
    (hp : IsPosEquilibrium N p) (r : Runs N x) (t : ℝ) :
    dist (x t) p ≤ 55.5*Real.sqrt (M-N) := by
  obtain ⟨a,c,d,e⟩ := (components m h hp r).1 t
  have n := Real.sqrt_nonneg (M-N)
  apply (dist_pi_le_iff (by positivity : 0 ≤ 55.5*Real.sqrt (M-N))).mpr
  intro i
  rw [Real.dist_eq]
  fin_cases i
  · change |U (x t)-U p| ≤ _
    linarith only [a,n]
  · change |I (x t)-I p| ≤ _
    linarith only [c,n]
  · exact d.le
  · change |V (x t)-V p| ≤ _
    linarith only [e,n]

theorem near_point {K : NonemptyCompacts State} {R : ℝ} (n : 0 ≤ R)
    (h : ∀ z ∈ K, dist z p ≤ R) : dist K (point p) ≤ R := by
  rw [Metric.NonemptyCompacts.dist_eq]
  apply Metric.hausdorffDist_le_of_mem_dist n
  · exact fun z hz => ⟨p,mem_singleton _,h z hz⟩
  · intro z hz
    obtain ⟨w,hw⟩ := K.nonempty
    have e : z = p := hz
    exact ⟨w,hw,by rw [e,dist_comm]; exact h w hw⟩

theorem far_point {K : NonemptyCompacts State} (q : State) {z : State} (hz : z ∈ K) :
    |E z-E q| ≤ dist K (point q) := by
  have fin := Metric.hausdorffEDist_ne_top_of_nonempty_of_bounded
    K.nonempty (point q).nonempty K.isCompact.isBounded (point q).isCompact.isBounded
  have v := Metric.infDist_le_hausdorffDist_of_mem hz fin
  change Metric.infDist z {q} ≤ dist K (point q) at v
  rw [Metric.infDist_singleton] at v
  rw [←Real.dist_eq]
  exact (dist_le_pi_dist z q 2).trans v

theorem lower (m : IsHopfThreshold M) (h : N ∈ active M) (q : State) :
    13*Real.sqrt (M-N) < dist (attractor M N) (point q) := by
  obtain ⟨y,r⟩ := (period m h.1 h.2).1.2.1
  obtain ⟨_,⟨s,_,a,_⟩,t,_,c,_⟩ := components m h (center_equilibrium (admissible m h)) r
  have k (t) : y t ∈ attractor M N := by
    change y t ∈ (attractor M N : Set State)
    rw [periodic_set m h r]
    exact mem_range_self t
  have b := (abs_le.mp (far_point q (k s))).2
  have d := (abs_le.mp (far_point q (k t))).1
  linarith only [a,b,c,d]

theorem distance_center (m : IsHopfThreshold M) (h : N ∈ active M)
    (hp : IsPosEquilibrium N p) :
    13*Real.sqrt (M-N) < dist (attractor M N) (point p) ∧
    dist (attractor M N) (point p) ≤ 55.5*Real.sqrt (M-N) := by
  refine ⟨lower m h p,near_point (by positivity) ?_⟩
  obtain ⟨y,r⟩ := (period m h.1 h.2).1.2.1
  intro z hz
  change z ∈ (attractor M N : Set State) at hz
  rw [periodic_set m h r] at hz
  obtain ⟨t,rfl⟩ := hz
  exact outer m h hp r t

end
end AGlob.Basin.Branch

/-! Motion of the positive equilibrium in the original coordinates. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {M N : ℝ}

def quotient (a b : ℝ) :=
  (gg-dd*(a+b)-qw a*(gg*(1+kk)+(a+b)))/lw b

theorem q_increment {a : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    qw b - qw a = quotient a b * (b-a) := by
  have v := (lw_pos ha).ne'
  have w := (lw_pos hb).ne'
  unfold quotient qw
  field_simp
  unfold lw
  ring

theorem q_slope (h : Exact4 A) (l : A.B < b) (u : b ≤ Window.top A.B) :
    -0.29 ≤ quotient A.B b ∧ quotient A.B b ≤ -0.28 := by
  have v : fullBox.holds b := by
    have q := h.hb
    unfold Window.top Window.step at u
    norm_num [IB.holds,fullBox,iB,baseS] at q ⊢
    constructor <;> linarith only [q.1,q.2,l,u]
  have z := h.hb.add v
  have a := (gg_ib.sub (dd_ib.mul z)).sub
    ((params_ib h.hb).hq.mul ((gg_ib.mul (one_ib.add kk_ib)).add z))
  have g := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul v)).add (v.mul v)
  have f : IB.holds ⟨-290000000000000000000000,-280000000000000000000000⟩ (quotient A.B b) :=
    (a.divPos g (by decide +kernel)).widen _ (by decide +kernel)
  norm_num [IB.holds,baseS] at f
  constructor <;> linarith only [f.1,f.2]

theorem drift (h : Exact4 A) (l : A.B < b) (u : b ≤ Window.top A.B) :
    dist (eq4 b) (eq4 A.B) ≤ 40*(nw A.B - nw b) := by
  obtain ⟨a,c⟩ := parameter_range h l u
  have s := q_slope h l u
  have t := q_increment h.bpos.le (h.bpos.trans l).le
  have q : -0.29*(b-A.B) ≤ qw b - qw A.B ∧ qw b - qw A.B ≤ -0.28*(b-A.B) := by
    rw [t]
    exact ⟨mul_le_mul_of_nonneg_right s.1 (sub_nonneg.mpr l.le),
      mul_le_mul_of_nonneg_right s.2 (sub_nonneg.mpr l.le)⟩
  have i := ell_n h.bpos.le
  have j := ell_n (h.bpos.trans l).le
  norm_num [ell,mm,kk,gg,ee,ff,dd] at i j
  apply (dist_pi_le_iff (by linarith only [a,l] : 0 ≤ 40*(nw A.B - nw b))).mpr
  intro k
  rw [Real.dist_eq,abs_le]
  fin_cases k
  · change -(40*_) ≤ (pw b*1+0)-(pw A.B*1+0) ∧ (pw b*1+0)-(pw A.B*1+0) ≤ _
    constructor <;> linarith only [a,c,l,q.1,q.2,i,j]
  · change -(40*_) ≤ (kk*qw b*1+0)-(kk*qw A.B*1+0) ∧ (kk*qw b*1+0)-(kk*qw A.B*1+0) ≤ _
    norm_num [kk,ee]
    constructor <;> linarith only [a,c,l,q.1,q.2]
  · change -(40*_) ≤ (qw b*1+0)-(qw A.B*1+0) ∧ (qw b*1+0)-(qw A.B*1+0) ≤ _
    constructor <;> linarith only [a,c,l,q.1,q.2]
  · change -(40*_) ≤ (mm*qw b*1+nw b/ff)-(mm*qw A.B*1+nw A.B/ff) ∧
      (mm*qw b*1+nw b/ff)-(mm*qw A.B*1+nw A.B/ff) ≤ _
    norm_num [mm,kk,gg,ee,ff,dd]
    constructor <;> linarith only [a,c,l,q.1,q.2]

theorem center_drift (m : IsHopfThreshold M) (l : 0.0008164 ≤ N) (u : N < M) :
    dist (center N) (center M) ≤ 40*(M-N) := by
  obtain ⟨A,h,e,_⟩ := critical_frame m
  have hm := center_equilibrium (show M ∈ Ioo (0:ℝ) δ_V from ⟨m.1,m.2.1⟩)
  have hn := center_equilibrium (admissible m (show N ∈ active M from ⟨l,u⟩))
  obtain ⟨b,hb,g,f,rfl⟩ := Window.cover h l (u.trans_eq e.symm)
  have a := h.hb
  have j := f
  unfold Window.top Window.step at j
  norm_num [IB.holds,iB,baseS] at a
  have ub : b < 1 := by linarith only [a.2,j]
  rw [←e] at hm ⊢
  rw [eq_unique hb ub hn,eq_unique h.bpos (g.trans ub) hm]
  exact drift h g f

end
end AGlob.Basin.Branch

/-! A two-sided square-root bound at the threshold rules out Lipschitz continuity. -/
namespace AGlob.Basin.Branch
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N : ℝ}

/-- The equilibrium used for the Hausdorff comparison is at the threshold,
even though the orbit is at the lower parameter N. -/
theorem critical_distance (m : IsHopfThreshold M) (l : 0.0008164 ≤ N) (u : N < M) :
    13*Real.sqrt (M-N) < dist (attractor M N) (attractor M M) ∧
    dist (attractor M N) (attractor M M) < 55.6*Real.sqrt (M-N) := by
  have h : N ∈ active M := ⟨l,u⟩
  have eq : attractor M M = point (center M) := if_neg (lt_irrefl M)
  rw [eq]
  refine ⟨lower m h _,?_⟩
  have e := (distance_center m h (center_equilibrium (admissible m h))).2
  have s := center_drift m l u
  have g : dist (point (center N)) (point (center M)) = dist (center N) (center M) :=
    Metric.hausdorffDist_singleton
  have r : 0 < Real.sqrt (M-N) := Real.sqrt_pos.mpr (sub_pos.mpr u)
  have f : Real.sqrt (M-N) < 0.002 := by
    apply (sq_lt_sq₀ r.le (by norm_num : (0:ℝ) ≤ 0.002)).mp
    rw [Real.sq_sqrt (sub_nonneg.mpr u.le)]
    linarith only [l,(critical_band m).2]
  have z := mul_lt_mul_of_pos_left f r
  rw [←pow_two,Real.sq_sqrt (sub_nonneg.mpr u.le)] at z
  apply (dist_triangle _ (point (center N)) _).trans_lt
  rw [g]
  linarith only [s,e,z,r]

theorem unbounded_slope (m : IsHopfThreshold M) :
    Tendsto (fun N => dist (attractor M N) (attractor M M)/(M-N)) (𝓝[<] M) atTop := by
  have l : 0.0008164 < M := lt_trans (by norm_num) (critical_band m).1
  apply tendsto_atTop.2
  intro C
  have hn : Tendsto (fun N : ℝ => N) (𝓝[<] M) (𝓝 M) := nhdsWithin_le_nhds
  have v : Tendsto (fun N => C*Real.sqrt (M-N)) (𝓝[<] M) (𝓝 0) := by
    have d := (Real.continuous_sqrt.continuousAt.tendsto.comp
      ((tendsto_const_nhds (x:=M)).sub hn)).const_mul C
    simpa only [Function.comp_def,sub_self,Real.sqrt_zero,mul_zero] using d
  filter_upwards [Ioo_mem_nhdsLT l, v.eventually (eventually_lt_nhds (by norm_num : (0:ℝ) < 13))]
    with N k b
  have w := sub_pos.mpr k.2
  have q := mul_lt_mul_of_pos_right b (Real.sqrt_pos.mpr w)
  rw [mul_assoc,←pow_two,Real.sq_sqrt w.le] at q
  exact (le_div_iff₀ w).mpr (q.trans (critical_distance m k.1.le k.2).1).le

theorem no_lipschitz (m : IsHopfThreshold M) {a : ℝ} (ha : a < M) :
    ∀ C, ¬ LipschitzOnWith C (attractor M) (Icc a M) := by
  intro C k
  obtain ⟨n,hn,hi⟩ := ((unbounded_slope m).eventually (eventually_gt_atTop (C:ℝ)) |>.and
    (Ioo_mem_nhdsLT ha)).exists
  have t := k.dist_le_mul n (Ioo_subset_Icc_self hi) M (right_mem_Icc.mpr ha.le)
  rw [dist_comm n M,Real.dist_eq,abs_of_pos (sub_pos.mpr hi.2)] at t
  exact ((lt_div_iff₀ (sub_pos.mpr hi.2)).mp hn).not_ge t

end
end AGlob.Basin.Branch

#print axioms AGlob.Basin.Branch.admissible
#print axioms AGlob.Basin.Branch.one_turn
#print axioms AGlob.Basin.Branch.compact_range
#print axioms AGlob.Basin.Branch.same_range
#print axioms AGlob.Basin.Branch.bounded
#print axioms AGlob.Basin.Branch.mark
#print axioms AGlob.Basin.Branch.compact
#print axioms AGlob.Basin.Branch.inside
#print axioms AGlob.Basin.Branch.least_of_short
#print axioms AGlob.Basin.Branch.tracking
#print axioms AGlob.Basin.Branch.completes
#print axioms AGlob.Basin.Branch.survives
#print axioms AGlob.Basin.Branch.marked_limit
#print axioms AGlob.Basin.Branch.orbit_eq
#print axioms AGlob.Basin.Branch.early
#print axioms AGlob.Basin.Branch.proximity
#print axioms AGlob.Basin.Branch.data_limit
#print axioms AGlob.Basin.Branch.regular
#print axioms AGlob.Basin.Branch.continuous_period
#print axioms AGlob.Basin.Branch.continuous_orbit
#print axioms AGlob.Basin.Branch.center_equilibrium
#print axioms AGlob.Basin.Branch.center_unique
#print axioms AGlob.Basin.Branch.included
#print axioms AGlob.Basin.Branch.periodic_set
#print axioms AGlob.Basin.Branch.equilibrium_set
#print axioms AGlob.Basin.Branch.recurrent
#print axioms AGlob.Basin.Branch.quiet
#print axioms AGlob.Basin.Branch.continuous_attractor
#print axioms AGlob.Basin.Branch.continuous_duration
#print axioms AGlob.Basin.Branch.uniform_duration
#print axioms AGlob.Basin.Branch.valid
#print axioms AGlob.Basin.Branch.matrix_row
#print axioms AGlob.Basin.Branch.q_range
#print axioms AGlob.Basin.Branch.scales
#print axioms AGlob.Basin.Branch.convert_row
#print axioms AGlob.Basin.Branch.offset_near
#print axioms AGlob.Basin.Branch.offset_band
#print axioms AGlob.Basin.Branch.project
#print axioms AGlob.Basin.Branch.leading_norm
#print axioms AGlob.Basin.Branch.axis
#print axioms AGlob.Basin.Branch.Valid.lower_mul
#print axioms AGlob.Basin.Branch.Valid.upper_mul
#print axioms AGlob.Basin.Branch.respond
#print axioms AGlob.Basin.Branch.extremes
#print axioms AGlob.Basin.Branch.joint_near
#print axioms AGlob.Basin.Branch.joint_band
#print axioms AGlob.Basin.Branch.joint_window
#print axioms AGlob.Basin.Branch.joint
#print axioms AGlob.Basin.Branch.components
#print axioms AGlob.Basin.Branch.outer
#print axioms AGlob.Basin.Branch.near_point
#print axioms AGlob.Basin.Branch.far_point
#print axioms AGlob.Basin.Branch.lower
#print axioms AGlob.Basin.Branch.distance_center
#print axioms AGlob.Basin.Branch.q_increment
#print axioms AGlob.Basin.Branch.q_slope
#print axioms AGlob.Basin.Branch.drift
#print axioms AGlob.Basin.Branch.center_drift
#print axioms AGlob.Basin.Branch.critical_distance
#print axioms AGlob.Basin.Branch.unbounded_slope
#print axioms AGlob.Basin.Branch.no_lipschitz
```

### File `AASPersistence.lean`

```lean
import AASBranch

/-!
# Stability under changes in parameter and initial state for the AAS system

By @0thomas with Codex (GPT-6). Uses the part (a) stability theorem,
the orbital stability statement and the continuity proved in AASBranch.
In AGlob.Basin.Persistence see stable, uniform, relative_open and accuracy_matters.
-/

set_option format.width 180

/-! Persistence under a constant perturbation of the parameter. -/
namespace AGlob.Basin.Persistence
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace Branch
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {N P ε r : ℝ} {x y : Path} {S : Set State}

def Stable (N : ℝ) (S : Set State) : Prop :=
  ∀ ε > 0, ∃ d > 0, ∀ {P : ℝ} {x : Path}, P ∈ Ioo (0:ℝ) δ_V → dist P N < d →
    IsSolution P x → Metric.infDist (x 0) S < d →
    ∀ t, 0 ≤ t → Metric.infDist (x t) S < ε

def Block (S : Set State) (ε r : ℝ) (P : ℝ) (z : State) : Prop :=
  P ∈ Ioo (0:ℝ) δ_V → ∀ x : Path, IsSolution P x → x 0 = z →
    ∃ T : ℝ, 1 ≤ T ∧ Metric.infDist (x T) S < r ∧
        ∀ t ∈ Icc (0:ℝ) T, Metric.infDist (x t) S < ε

theorem repeat_block (ns : S.Nonempty)
    (hn : P ∈ Ioo (0:ℝ) δ_V)
    (b : ∀ z ∈ Metric.cthickening r S ∩ {v | InNonnegOrthant v}, Block S ε r P z)
    (n : ℕ) (s : IsSolution P x) (h : Metric.infDist (x 0) S < r) :
    ∀ t ∈ Icc (0:ℝ) n, Metric.infDist (x t) S < ε := by
  have step (y : Path) (a : IsSolution P y) (m : Metric.infDist (y 0) S < r) :=
    b _ ⟨Metric.thickening_subset_cthickening r S
      ((Metric.mem_thickening_iff_infDist_lt ns).mpr m),a.1 0 le_rfl⟩ hn y a rfl
  induction n generalizing x with
  | zero =>
    intro t ht
    obtain ⟨T,ht',_,v⟩ := step x s h
    exact v t ⟨ht.1,ht.2.trans ((Nat.cast_zero (R:=ℝ)).le.trans (zero_le_one.trans ht'))⟩
  | succ n ih =>
    intro t ht
    obtain ⟨T,ht',f,v⟩ := step x s h
    rcases le_total t T with early|late
    · exact v t ⟨ht.1,early⟩
    · have a := shift_sol s (show 0 ≤ T by linarith only [ht'])
      have d : Metric.infDist (x (T+0)) S < r := by simpa only [add_zero] using f
      have u := ht.2
      rw [Nat.cast_succ] at u
      simpa only [add_sub_cancel] using ih a d (t-T) ⟨sub_nonneg.mpr late,by linarith only [u,ht']⟩

theorem robust_block (hn : N ∈ Ioo (0:ℝ) δ_V) (hy : IsSolution N y)
    (ha : Attracted y x) (he : 0 < ε) (hr : 0 < r)
    (u : ∀ t, 0 ≤ t → Metric.infDist (y t) (range x) < ε/2) :
    ∀ᶠ z : ℝ × State in 𝓝 (N,y 0), Block (range x) ε r z.1 z.2 := by
  obtain ⟨T,k,m⟩ := ((eventually_ge_atTop (1:ℝ)).and
    (ha.eventually (eventually_lt_nhds (half_pos hr)))).exists
  obtain ⟨d,p,v⟩ := follow hn hy T (lt_min (half_pos he) (half_pos hr))
  apply Metric.eventually_nhds_iff.mpr
  refine ⟨d,p,?_⟩
  intro z hz h w s e
  rw [Prod.dist_eq,max_lt_iff] at hz
  have a := v h s hz.1 (by rw [e]; exact hz.2)
  refine ⟨T,k,?_,?_⟩
  · have j := (lt_min_iff.mp (a T ⟨by linarith only [k],le_rfl⟩)).2
    exact Metric.infDist_le_infDist_add_dist.trans_lt ((add_lt_add m j).trans_eq (add_halves r))
  · intro t ht
    have j := (lt_min_iff.mp (a t ht)).1
    exact Metric.infDist_le_infDist_add_dist.trans_lt
      ((add_lt_add (u _ ht.1) j).trans_eq (add_halves ε))

theorem closed_orthant : IsClosed {z : State | InNonnegOrthant z} := by
  unfold InNonnegOrthant
  rw [Set.ofPred_forall]
  exact isClosed_iInter fun i => isClosed_le continuous_const (continuous_apply i)

theorem orbital_stable (hn : N ∈ Ioo (0:ℝ) δ_V) (hy : Runs N y) (a : Orbital N y) :
    Stable N (range y) := by
  intro ε he
  obtain ⟨r,hr,l⟩ := a _ (half_pos he)
  let K := Metric.cthickening (r/2) (range y) ∩ {v | InNonnegOrthant v}
  have c : IsCompact K := (compact_range hy).cthickening.inter_right closed_orthant
  have every (z : State) (hz : z ∈ K) :
      ∀ᶠ q : ℝ × State in 𝓝 (N,z), Block (range y) ε (r/2) q.1 q.2 := by
    obtain ⟨w,e,s,_,_⟩ := Entry.initial_value hn.1 hn.2 hz.2
    have d := (Metric.mem_thickening_iff_infDist_lt (range_nonempty y)).mp
      (Metric.cthickening_subset_thickening' hr (half_lt_self hr) _ hz.1)
    rw [←e] at d ⊢
    obtain ⟨h,g⟩ := l w s d
    exact robust_block hn s h he (half_pos hr) g
  obtain ⟨δ,p,f⟩ := Metric.eventually_nhds_iff.mp
    (c.eventually_forall_of_forall_eventually (P:=Block (range y) ε (r/2)) every)
  refine ⟨min δ (r/2),lt_min p (half_pos hr),?_⟩
  intro P x hp t s d u hu
  obtain ⟨n,k⟩ := exists_nat_gt u
  exact repeat_block (range_nonempty y) hp (f (lt_min_iff.mp t).1) n s
    (lt_min_iff.mp d).2 u ⟨hu,k.le⟩

end
end AGlob.Basin.Persistence

/-! Uniform eventual estimates for perturbed paths from compact subsets of the basin. -/
namespace AGlob.Basin.Persistence
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace Branch
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N P ε : ℝ} {S K : Set State} {x : Path}

def Approaches (x : Path) (S : Set State) :=
  Tendsto (fun t => Metric.infDist (x t) S) atTop (𝓝 0)

/-- Each point in K has a neighborhood that shares the given eventual bound,
with one time and radius for the entire compact set. -/
def Eventual (N : ℝ) (S : Set State) (ε : ℝ) (K : Set State) :=
  ∃ d > 0, ∃ T : ℝ, 0 ≤ T ∧ ∀ z ∈ K, ∀ {P : ℝ} {x : Path},
    P ∈ Ioo (0:ℝ) δ_V → dist P N < d → IsSolution P x → dist (x 0) z < d →
    ∀ t, T ≤ t → Metric.infDist (x t) S < ε

theorem union_estimate {J : Set State} (h : Eventual N S ε K) (g : Eventual N S ε J) :
    Eventual N S ε (K ∪ J) := by
  obtain ⟨r,hr,T,p,f⟩ := h
  obtain ⟨s,hs,L,q,u⟩ := g
  refine ⟨min r s,lt_min hr hs,max T L,p.trans (le_max_left _ _),?_⟩
  intro z hz P x hp a b c t ht
  rcases hz with h|h
  · exact f z h hp (lt_min_iff.mp a).1 b (lt_min_iff.mp c).1 t (max_le_iff.mp ht).1
  · exact u z h hp (lt_min_iff.mp a).2 b (lt_min_iff.mp c).2 t (max_le_iff.mp ht).2

theorem near_start (hn : N ∈ Ioo (0:ℝ) δ_V) (st : Stable N S)
    (s : IsSolution N x) (h : Approaches x S) (he : 0 < ε) :
    ∃ r > 0, Eventual N S ε (Metric.ball (x 0) r) := by
  obtain ⟨d,p,v⟩ := st _ he
  obtain ⟨T,ht,u⟩ := ((eventually_ge_atTop (0:ℝ)).and
    (h.eventually (eventually_lt_nhds (half_pos p)))).exists
  obtain ⟨r,hr,l⟩ := follow hn s T (half_pos p)
  refine ⟨r/2,half_pos hr,min d (r/2),lt_min p (half_pos hr),T,ht,?_⟩
  intro z hz P y hp a b c t f
  have close : dist (y 0) (x 0) < r :=
    (dist_triangle _ z _).trans_lt ((add_lt_add (lt_min_iff.mp c).2 (Metric.mem_ball.mp hz)).trans_eq
      (add_halves r))
  have g := l hp b (((lt_min_iff.mp a).2).trans (half_lt_self hr)) close T ⟨ht,le_rfl⟩
  have hit : Metric.infDist (y T) S < d :=
    Metric.infDist_le_infDist_add_dist.trans_lt ((add_lt_add u g).trans_eq (add_halves d))
  have j := v hp (lt_min_iff.mp a).1 (shift_sol b ht) (by simpa only [add_zero] using hit)
    (t-T) (sub_nonneg.mpr f)
  simpa only [add_sub_cancel] using j

theorem uniform_compact (hn : N ∈ Ioo (0:ℝ) δ_V) (st : Stable N S)
    (hK : IsCompact K) (basin : ∀ z ∈ K, ∃ x : Path, x 0 = z ∧ IsSolution N x ∧ Approaches x S)
    (he : 0 < ε) : Eventual N S ε K := by
  refine hK.induction_on (p:=Eventual N S ε) ?_ ?_ (fun _ _ => union_estimate) ?_
  · exact ⟨1,one_pos,0,le_rfl,fun _ e => e.elim⟩
  · intro J H u v
    obtain ⟨r,p,T,h,f⟩ := v
    exact ⟨r,p,T,h,fun z hz => f z (u hz)⟩
  · intro z hz
    obtain ⟨y,e,s,a⟩ := basin _ hz
    obtain ⟨r,p,t⟩ := near_start hn st s a he
    rw [e] at t
    exact ⟨_,mem_nhdsWithin_of_mem_nhds (Metric.ball_mem_nhds z p),t⟩

/-- Admissible initial states. At and above the threshold there is no exception. -/
def basin (M N : ℝ) : Set State := {z | InNonnegOrthant z ∧ 0 < U z ∧
  (N < M → z ∉ StableSet N (Branch.center N))}

theorem stable (m : IsHopfThreshold M) (h : N ∈ domain) : Stable N (attractor M N) := by
  rcases lt_or_ge N M with k|k
  · obtain ⟨_,_,_,T,y,c,o,_⟩ := Spin.global_cycle m h.1 k
    have r : Runs N y := ⟨c.solves,c.positive 0 0,c.varies,T,c.duration,c.periodic⟩
    rw [periodic_set m ⟨h.1,k⟩ r]
    exact orbital_stable (included h) r o
  · obtain ⟨_,p,hp,_,_,_,v⟩ := stability_of_threshold m k h.2
    rw [equilibrium_set h k hp]
    intro ε he
    obtain ⟨r,d,f⟩ := v ε he
    refine ⟨r,d,?_⟩
    intro P y hP a b c t l
    rw [Metric.infDist_singleton] at c ⊢
    exact f hP a b c t l

theorem attracts (m : IsHopfThreshold M) (h : N ∈ domain) (s : IsSolution N x)
    (hx : x 0 ∈ basin M N) : Approaches x (attractor M N) := by
  rcases lt_or_ge N M with k|k
  · obtain ⟨p,hp,_,T,y,c,_,v,_⟩ := Spin.global_cycle m h.1 k
    have r : Runs N y := ⟨c.solves,c.positive 0 0,c.varies,T,c.duration,c.periodic⟩
    rw [periodic_set m ⟨h.1,k⟩ r]
    rw [center_unique (included h) hp] at v
    exact v x s hx.2.1 (hx.2.2 k)
  · obtain ⟨_,p,hp,_,v,_⟩ := stability_of_threshold m k h.2
    rw [equilibrium_set h k hp]
    simpa only [Approaches,Metric.infDist_singleton] using
      tendsto_iff_dist_tendsto_zero.mp (v x s hx.2.1)

theorem eventual (m : IsHopfThreshold M) (h : N ∈ domain)
    (hK : IsCompact K) (good : K ⊆ basin M N) (he : 0 < ε) :
    Eventual N (attractor M N) ε K := by
  refine uniform_compact (included h) (stable m h) hK ?_ he
  intro z hz
  obtain ⟨y,e,s,_,_⟩ := Entry.initial_value (included h).1 (included h).2 (good hz).1
  exact ⟨y,e,s,attracts m h s (by rw [e]; exact good hz)⟩

end
end AGlob.Basin.Persistence

/-! Uniform attraction over joint compact families of parameters and initial data. -/
namespace AGlob.Basin.Persistence
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace Branch
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N P ε : ℝ} {K J : Set (ℝ × State)} {x : Path}

def family (M : ℝ) : Set (ℝ × State) := {q | q.1 ∈ domain ∧ q.2 ∈ basin M q.1}

def Tracks (M ε : ℝ) (K : Set (ℝ × State)) : Prop :=
  ∃ d > 0, ∃ T : ℝ, 0 ≤ T ∧ ∀ q ∈ K, ∀ {P : ℝ} {x : Path}, P ∈ domain →
    IsSolution P x → dist (P,x 0) q < d →
    ∀ t, T ≤ t → Metric.infDist (x t) (attractor M P) < ε

theorem tracks_union (h : Tracks M ε K) (g : Tracks M ε J) : Tracks M ε (K ∪ J) := by
  obtain ⟨r,hr,T,p,f⟩ := h
  obtain ⟨s,hs,L,q,u⟩ := g
  refine ⟨min r s,lt_min hr hs,max T L,p.trans (le_max_left _ _),?_⟩
  intro z hz P x hp a b t ht
  rcases hz with h|h
  · exact f z h hp a (lt_min_iff.mp b).1 t (max_le_iff.mp ht).1
  · exact u z h hp a (lt_min_iff.mp b).2 t (max_le_iff.mp ht).2

theorem change_set (A B : NonemptyCompacts State) (z : State) :
    Metric.infDist z B ≤ Metric.infDist z A + dist A B :=
  Metric.infDist_le_infDist_add_hausdorffDist
    (Metric.hausdorffEDist_ne_top_of_nonempty_of_bounded
       A.nonempty B.nonempty A.isCompact.isBounded B.isCompact.isBounded)

theorem local_track (m : IsHopfThreshold M) {q : ℝ × State} (h : q ∈ family M)
    (he : 0 < ε) : ∃ r > 0, Tracks M ε (Metric.ball q r) := by
  obtain ⟨N,z⟩ := q
  have hn : N ∈ domain := h.1
  have ok : {z} ⊆ basin M N := singleton_subset_iff.mpr h.2
  obtain ⟨a,p,T,ht,v⟩ := eventual m hn isCompact_singleton ok (half_pos he)
  obtain ⟨b,t,f⟩ := Metric.continuousWithinAt_iff.mp (continuous_attractor m N hn) _ (half_pos he)
  let r := min a b
  have j := half_pos (show 0 < r from lt_min p t)
  refine ⟨r/2,j,r/2,j,T,ht,?_⟩
  intro w hw P x hp s c u hu
  have near : dist (P,x 0) (N,z) < r :=
    (dist_triangle _ w _).trans_lt ((add_lt_add c (Metric.mem_ball.mp hw)).trans_eq (add_halves r))
  rw [Prod.dist_eq,max_lt_iff] at near
  obtain ⟨i,k⟩ := lt_min_iff.mp near.1
  have g := v z (mem_singleton z) (included hp) i s (lt_min_iff.mp near.2).1 u hu
  have l := (dist_comm _ _).trans_lt (f hp k)
  exact (change_set _ _ _).trans_lt ((add_lt_add g l).trans_eq (add_halves ε))

/-- The tolerances are shared by all parameter-state pairs in a compact
part of the specified basin. The comparison uses the perturbed parameter.
The radius of the neighborhood may depend on the target accuracy. -/
theorem uniform (m : IsHopfThreshold M) (h : IsCompact K) (u : K ⊆ family M) (he : 0 < ε) :
    Tracks M ε K := by
  refine h.induction_on (p:=Tracks M ε) ?_ ?_ (fun _ _ => tracks_union) ?_
  · exact ⟨1,one_pos,0,le_rfl,fun _ e => e.elim⟩
  · intro J H a b
    obtain ⟨r,p,T,h,f⟩ := b
    exact ⟨r,p,T,h,fun z hz => f z (a hz)⟩
  · intro z hz
    obtain ⟨r,p,t⟩ := local_track m (u hz) he
    exact ⟨_,mem_nhdsWithin_of_mem_nhds (Metric.ball_mem_nhds z p),t⟩

theorem uniform_limit (m : IsHopfThreshold M) (h : IsCompact K) (u : K ⊆ family M)
    (he : 0 < ε) :
    ∃ T : ℝ, 0 ≤ T ∧ ∀ N x, (N,x 0) ∈ K → IsSolution N x →
      ∀ t ≥ T, Metric.infDist (x t) (attractor M N) < ε := by
  obtain ⟨d,p,T,ht,v⟩ := uniform m h u he
  exact ⟨T,ht,fun N x hx s => v _ hx (u hx).1 s (by simpa only [dist_self] using p)⟩

end
end AGlob.Basin.Persistence

/-! Separation of the periodic attractor from nearby equilibria. -/
namespace AGlob.Basin.Persistence
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace Branch
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N P : ℝ} {z : State}

theorem moving (m : IsHopfThreshold M) (h : N ∈ active M) (hz : z ∈ attractor M N) :
    rhs N z ≠ 0 := by
  obtain ⟨_,_,_,T,y,c,_,_⟩ := Spin.global_cycle m h.1 h.2
  have r : Runs N y := ⟨c.solves,c.positive 0 0,c.varies,T,c.duration,c.periodic⟩
  change z ∈ (attractor M N : Set State) at hz
  rw [periodic_set m h r] at hz
  obtain ⟨s,rfl⟩ := hz
  intro e
  have v := unique (admissible m h) (c.shift s) (equilibrium_sol ⟨c.positive s,e⟩)
    (by rw [add_zero])
  have g : ∀ᶠ t in atTop, y t = y s := by
    filter_upwards [eventually_ge_atTop s] with t ht
    simpa only [add_sub_cancel] using v (show t-s ∈ Ici (0:ℝ) from sub_nonneg.mpr ht)
  have f := recur c.duration c.periodic (P:=fun w => w = y s) g
  obtain ⟨u,_,ne⟩ := c.varies
  exact ne ((f u).trans (f 0).symm)

theorem buffer (m : IsHopfThreshold M) (h : N ∈ active M) :
    ∃ r > 0, ∀ {P : ℝ}, P ∈ Ioo (0:ℝ) δ_V → dist P N < r →
      r ≤ Metric.infDist (Branch.center P) (attractor M N) := by
  let S := ({N} : Set ℝ) ×ˢ (attractor M N : Set State)
  have c : IsCompact S := isCompact_singleton.prod (attractor M N).isCompact
  let V := {q : ℝ × State | rhs q.1 q.2 ≠ 0}
  have o : IsOpen V := isOpen_ne_fun lift_smooth.continuous.snd continuous_const
  have sub : S ⊆ V := by
    rintro ⟨P,z⟩ ⟨e,hz⟩
    change P = N at e
    subst P
    exact moving m h hz
  obtain ⟨r,p,k⟩ := c.exists_thickening_subset_open o sub
  refine ⟨r,p,?_⟩
  intro P hp g
  apply (Metric.le_infDist (attractor M N).nonempty).mpr
  intro z hz
  by_contra! no
  have j : (P,Branch.center P) ∈ Metric.thickening r S :=
    Metric.mem_thickening_iff.mpr ⟨(N,z),⟨mem_singleton _,hz⟩,Prod.dist_eq.trans_lt (max_lt g no)⟩
  exact k j (center_equilibrium hp).2

theorem avoids (m : IsHopfThreshold M) (h : N ∈ active M) (v : z ∈ basin M N) :
    ∃ d > 0, ∀ {P : ℝ} {w : State}, P ∈ Ioo (0:ℝ) δ_V → dist P N < d → dist w z < d →
      w ∉ StableSet P (Branch.center P) := by
  obtain ⟨r,p,u⟩ := buffer m h
  have k : N ∈ domain := ⟨h.1,(admissible m h).2⟩
  obtain ⟨δ,g,T,_,f⟩ := eventual m k isCompact_singleton (singleton_subset_iff.mpr v) (half_pos p)
  refine ⟨min δ r,lt_min g p,?_⟩
  rintro P w hp a b ⟨x,s,e,t⟩
  obtain ⟨j,l⟩ := lt_min_iff.mp a
  obtain ⟨q,hq,i⟩ := ((eventually_ge_atTop T).and (Metric.tendsto_nhds.mp t _ (half_pos p))).exists
  have d := f z (mem_singleton z) hp j s (by rw [e]; exact (lt_min_iff.mp b).1) q hq
  rw [dist_comm] at i
  exact (u hp l).not_gt (Metric.infDist_le_infDist_add_dist.trans_lt
    ((add_lt_add d i).trans_eq (add_halves r)))

def ambient := domain ×ˢ {z | InNonnegOrthant z}

theorem relative_open (m : IsHopfThreshold M) {q : ℝ × State}
    (h : q ∈ family M) (k : q.1 ≠ M) : family M ∈ 𝓝[ambient] q := by
  obtain ⟨N,z⟩ := q
  have hn : N ∈ domain := h.1
  have v : z ∈ basin M N := h.2
  have t : ∀ᶠ w in 𝓝 z, 0 < U w :=
    (continuous_apply (0:Fin 4)).continuousAt.eventually (eventually_gt_nhds v.2.1)
  obtain ⟨r,p,f⟩ := Metric.eventually_nhds_iff.mp t
  rcases lt_or_gt_of_ne (show N ≠ M from k) with l|l
  · obtain ⟨d,a,b⟩ := avoids m ⟨hn.1,l⟩ v
    refine Metric.mem_nhdsWithin_iff.mpr ⟨min r d,lt_min p a,?_⟩
    rintro ⟨P,w⟩ ⟨e,hp,hw⟩
    change P ∈ domain at hp
    have j : dist P N < min r d ∧ dist w z < min r d :=
      max_lt_iff.mp (Prod.dist_eq.symm.trans_lt (Metric.mem_ball.mp e))
    exact ⟨hp,hw,f (lt_min_iff.mp j.2).1,
      fun _ => b (included hp) (lt_min_iff.mp j.1).2 (lt_min_iff.mp j.2).2⟩
  · refine Metric.mem_nhdsWithin_iff.mpr ⟨min r (N-M),lt_min p (sub_pos.mpr l),?_⟩
    rintro ⟨P,w⟩ ⟨e,hp,hw⟩
    have j : dist P N < min r (N-M) ∧ dist w z < min r (N-M) :=
      max_lt_iff.mp (Prod.dist_eq.symm.trans_lt (Metric.mem_ball.mp e))
    have i := (lt_min_iff.mp j.1).2
    rw [Real.dist_eq] at i
    have a : M < P := by linarith only [(abs_lt.mp i).1]
    exact ⟨hp,hw,f (lt_min_iff.mp j.2).1,fun e => (a.asymm e).elim⟩

end
end AGlob.Basin.Persistence

/-! The allowed perturbation radius at the transition depends on the accuracy. -/
namespace AGlob.Basin.Persistence
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology Timing TopologicalSpace Branch
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

variable {M N : ℝ}

theorem critical_initial (m : IsHopfThreshold M) :
    (M,Branch.center M) ∈ family M := by
  have hn : M ∈ domain := ⟨le_of_lt (lt_trans (by norm_num) (critical_band m).1),m.2.1⟩
  have v := center_equilibrium (included hn)
  exact ⟨hn,fun i => (v.1 i).le,v.1 0,fun h => (lt_irrefl M h).elim⟩

theorem close_centers (m : IsHopfThreshold M) {d : ℝ} (hd : 0 < d) :
    ∃ N ∈ active M, dist (N,Branch.center N) (M,Branch.center M) < d := by
  have l : 0.0008164 < M := lt_trans (by norm_num) (critical_band m).1
  obtain ⟨N,h,k⟩ := exists_between (max_lt l (sub_lt_self M (show 0 < d/40 by positivity)))
  obtain ⟨a,b⟩ := max_lt_iff.mp h
  refine ⟨N,⟨a.le,k⟩,?_⟩
  rw [Prod.dist_eq,max_lt_iff]
  constructor
  · rw [dist_comm,Real.dist_eq,abs_of_pos (sub_pos.mpr k)]
    linarith only [b,hd]
  · exact (center_drift m a.le k).trans_lt (by linarith only [b])

theorem not_interior (m : IsHopfThreshold M) :
    family M ∉ 𝓝[ambient] (M,Branch.center M) := by
  intro h
  obtain ⟨d,p,s⟩ := Metric.mem_nhdsWithin_iff.mp h
  obtain ⟨N,l,v⟩ := close_centers m p
  have a := center_equilibrium (admissible m l)
  have k : (N,Branch.center N) ∈ family M := s
    ⟨Metric.mem_ball.mpr v,⟨l.1,(admissible m l).2⟩,fun i => (a.1 i).le⟩
  exact k.2.2.2 l.2 ⟨_,equilibrium_sol a,rfl,tendsto_const_nhds⟩

theorem accuracy_matters (m : IsHopfThreshold M) {d : ℝ} (hd : 0 < d) :
    ∃ N ∈ active M, ∃ x : Path, IsSolution N x ∧ 0 < U (x 0) ∧
      dist (N,x 0) (M,Branch.center M) < d ∧
      ¬ Approaches x (attractor M N) := by
  obtain ⟨N,l,v⟩ := close_centers m hd
  have a := center_equilibrium (admissible m l)
  refine ⟨N,l,fun _ => Branch.center N,equilibrium_sol a,a.1 0,v,?_⟩
  intro h
  have e : Metric.infDist (Branch.center N) (attractor M N) = 0 :=
    tendsto_nhds_unique tendsto_const_nhds h
  exact moving m l (((attractor M N).isCompact.isClosed.mem_iff_infDist_zero
    (attractor M N).nonempty).mpr e) a.2

end
end AGlob.Basin.Persistence

#print axioms AGlob.Basin.Persistence.repeat_block
#print axioms AGlob.Basin.Persistence.robust_block
#print axioms AGlob.Basin.Persistence.closed_orthant
#print axioms AGlob.Basin.Persistence.orbital_stable
#print axioms AGlob.Basin.Persistence.union_estimate
#print axioms AGlob.Basin.Persistence.near_start
#print axioms AGlob.Basin.Persistence.uniform_compact
#print axioms AGlob.Basin.Persistence.stable
#print axioms AGlob.Basin.Persistence.attracts
#print axioms AGlob.Basin.Persistence.eventual
#print axioms AGlob.Basin.Persistence.tracks_union
#print axioms AGlob.Basin.Persistence.change_set
#print axioms AGlob.Basin.Persistence.local_track
#print axioms AGlob.Basin.Persistence.uniform
#print axioms AGlob.Basin.Persistence.uniform_limit
#print axioms AGlob.Basin.Persistence.moving
#print axioms AGlob.Basin.Persistence.buffer
#print axioms AGlob.Basin.Persistence.avoids
#print axioms AGlob.Basin.Persistence.relative_open
#print axioms AGlob.Basin.Persistence.critical_initial
#print axioms AGlob.Basin.Persistence.close_centers
#print axioms AGlob.Basin.Persistence.not_interior
#print axioms AGlob.Basin.Persistence.accuracy_matters
```
