# Recurrent excursions on both sides of all four equilibrium levels

@0thomas with Codex (GPT-6) · 22 December 2026

## A global alternative for every parameter below the threshold

Consider the [Abernathy–Abernathy–Stevens system](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture) with the exact constants and forward solution convention in [PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10). Write $p=(P,Q,R,S)$ for its positive equilibrium at $N$, and $N_0$ for the first positive Routh–Hurwitz zero. Assume nonnegative initial data with $U(0)>0$.

**For every fixed $0<N<N_0$, every solution either converges exponentially to $p$, or makes arbitrarily late excursions strictly above and strictly below $p$ in each of the four coordinates.** The first alternative occurs on the global stable set of $p$. That set has Hausdorff dimension two and volume zero by [#18277](https://github.com/0thomas/left-to-solve-biology/blob/b10a269bbd0592739226c4e077b821b304df5fed/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-9.md).

The new assertion about the second alternative has uniform constants. Let $J$ be **any compact subset of $(0,N_0)$**. There exist $d,\tau,r>0$, independent of the choice of $N\in J$ and the solution, with the following properties.

* The starting point is outside the stable set if and only if $\|x(t)-p\|_\infty\ge 2d$ at arbitrarily late times.
* At every sufficiently late such time $t$, for **each** coordinate $j$ there are starting times $s_-,s_+\in[t-r,t+r]$ with
$$
x_j(v)<p_j-d\quad(s_-\le v\le s_-+\tau),\qquad
x_j(v)>p_j+d\quad(s_+\le v\le s_++\tau).
$$
* Thus one interval $[t-r,t+r+\tau]$ contains all eight excursions. Their order and their starting times can differ. The time after which the implication holds may depend on the solution. A related theorem permits any prescribed positive distance from $p$, changing the window radius.

The proof gives existence of these constants. It gives no numerical bound for the wait between such windows. It uses no integration certificate. In particular it applies on the entire lower interval where the global cycle claim still relies on an externally evaluated calculation. Oscillations alone do not prove periodicity or convergence to a single cycle.

## 1. Work with compact invariant sets

Call a compact nonempty set $K$ a sweep if each of its points occurs at time 1 on a forward solution staying in $K$ for all nonnegative time. A scalar observable attains its minimum and maximum on a sweep at points where its time derivative vanishes. If these zeros can occur only at $p$, the two extreme values are equal. The observable is then constant, so its time derivative vanishes everywhere in $K$ and $K=\{p\}$.

The omega-limit set of any solution under consideration is a sweep, with $U>0$ by the barrier estimate in `AAS.lean`. All four components are strictly positive on any such sweep. Evaluate the $V,I,E$ equations in that order at the respective minima. At a zero minimum each would have strictly positive derivative. A singleton sweep is therefore the positive equilibrium. A bounded forward path with this as its entire limit set converges to $p$.

In the following let $K$ be a nonsingleton sweep with $U>0$. Put
$$
u=U-P,\qquad i=I-Q,\qquad e=E-R,\qquad v=V-S,
$$
$$
a=\alpha\delta_I,\quad \lambda=\delta_E,\quad f=\delta_V,\quad
b=a/c,\quad g=b(f-\lambda),\quad z=v-be,\quad H=1+c/\lambda+a/f .
$$
The exact filter and logarithmic identities are
$$
e'=ci-\lambda e,\qquad v'=ai-fv,\qquad
z'=-fz-ge=-\lambda z-(f-\lambda)v,\qquad
B_0'=-u-Hi,\quad B_0=\log U-E/\lambda-V/f .
$$

## 2. Two distinct obstructions to one-sided variation in U

First set
$$
D=\delta_I+R-Pa/f+Qc/\lambda>0 .
$$
Indeed $Q(\delta_I+R-Pa/f)=PN/f>0$. For the scalar function
$$
B=I+\frac P f V-\frac Q\lambda E+\frac{e^2}{2c}+\frac{z^2}{100}
-\frac D H B_0
$$
direct differentiation and the equilibrium equations give
$$
B'=(V+D/H)u-\mathcal L(e,z),\qquad
\mathcal L(e,z)=\frac{\lambda}{c}e^2+\frac{2z(fz+ge)}{100}.
$$
With the stated constants $\mathcal L(e,z)\ge(e^2+z^2)/10^5$. This follows by an exact nonnegative linear combination of $(e+10z)^2,e^2,z^2$. If $u\le0$ throughout $K$, equality $B'=0$ forces $u=e=z=0$, so $v=0$. The point maximizes $U$, hence $U'=0$ and $i=0$ too. The extremum argument in section 1 contradicts nontriviality.

For the other direction set
$$
\beta=\frac P a\left(\frac S Q\right)^2,\quad k=\beta N/S^2,\quad
L=c/\lambda+ka/f,\quad
C=\log I+\beta\log V-E/\lambda-kV/f-(L/H)B_0 .
$$
The second identity is
$$
C'=\left(\frac V I+\frac L H\right)u
  +P\left(\frac V I-\frac S Q\right)^2\frac I V
  +k\frac{v^2}{V}.
$$
It follows by expanding the two squares, using $PS=Q(R+\delta_I)$ and $fS=N+aQ$. If $u\ge0$ throughout $K$, vanishing of the derivative forces $u=v=i=0$. At this minimum of $U$, $U'=0$ forces $e=0$. The same contradiction proves that $U$ takes values on both sides of $P$.

## 3. Crossing the E, V and I levels

Suppose $e\ge0$. At the maximum of $z$, its first equation forces $z\le0$. Use
$$
W=\log U-\log P+e/c-(1+1/f)z,\qquad
W'=-u-T e+fz,\quad T=1+\lambda/c+b\lambda/f-g .
$$
At a maximum of $W$, one has $u=-Te+fz\le0$. The $U$ equation at its own maximum gives $U\le1$ throughout $K$, and $P\le1$. Thus $\log U-\log P\le u$ here. The exact constants satisfy $T>1/c$ and $f>1+1/f$, so $W\le0$ at the maximum. It follows that $U\le P$ everywhere on $K$, a contradiction. When $e\le0$, minimize $z$ and $W$ instead. Then $z\ge0$ and the logarithmic inequality reverses at the minimum of $W$, forcing $U\ge P$ throughout $K$. Hence both signs of $e$ occur. Finally, $v\ge0$ implies $z\le0$ by its second equation at a maximum, and therefore $e\ge0$. The reverse sign gives $e\le0$. This proves both crossings for $V$.

For $I$, if $I\ge Q$ then $E\ge R$, $V\ge S$ by their two minimum equations. The opposite assumption $I\le Q$ forces the opposite upper bounds at the maxima. Either contradicts the preceding conclusions. The Lean proof also checks the direct $I$ comparison via the stationary extrema, extending the argument of [PR #1126](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1126) to arbitrary sweeps.

## 4. Why the margins are uniform

All the sweeps have weighted size at most two, by the differential inequality for the load at a maximizing point. At a minimum of the barrier $U\exp[-5000I-E-V/f]$, its logarithmic derivative vanishes. The lower bound $1-N_0/f-U(1+5000V)$ for that derivative is strictly positive on $U=0$. Compactness therefore puts all the sweeps in a common compact region away from $U=0$.

There is also a local obstruction to shrinking onto $p$. In real spectral coordinates for the equilibrium at a fixed limiting parameter, the difference of two states has a stable pair $s$ and an unstable pair $w$. In a small neighborhood,
$$
\frac{d}{dt}\left(|w|^2-|s|^2\right)>0
$$
for distinct states. This follows by halving the allowed velocity error in the cone calculation of #18277. The inequality works for **any common parameter** of the two solutions because the additive input cancels in their difference. At the maximum and minimum of this quadratic form on $K\times K$, the derivative must vanish. Both values are zero, so any sweep contained in that neighborhood is a singleton.

If a uniform margin failed, take sweeps whose margin tends to zero and pass to a limiting parameter in $J$. Their compact set limit is again a positive sweep. For each marked point, take an incoming path segment of length one and use continuous dependence with varying parameter to pass it to the limit. The limit cannot be a singleton, by the preceding neighborhood result. Every coordinate therefore takes values strictly on both sides of the limiting equilibrium. The argument for singleton sweeps gives convergence of the corresponding equilibria as well. The strict inequalities persist, a contradiction. Lean uses an ultrafilter to select the limits and proves both neighborhood inclusions needed in this argument.

## 5. Why one finite window suffices

If increasingly long windows could miss an excursion, center them on late visits at least a fixed positive distance from $p$. They can be chosen entirely in a common compact region with $U$ bounded below. Pass to the limit at every fixed time offset. Continuous dependence shows that the resulting function on the real line is a complete trajectory for the limiting parameter. The closure of its range is a positive sweep. Its central point is away from $p$, so it is nontrivial.

The same uniform strict margins apply to this closed range. Finitely many real offsets realize all eight strict inequalities, which transfer back to long windows. This contradicts the choice of windows. Finally a common bound for the velocity on the compact region turns a margin $2d$ at a point into a margin $d$ on an interval of a common positive length.

## Checking the Lean statements

The file `AASOscillation.lean` imports `AASSaddle.lean` from #18277, which imports `AAS.lean` from [#18198](https://github.com/0thomas/left-to-solve-biology/blob/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md). These names are under `AGlob.Basin.Osc`.

| Theorems | What they check |
|---|---|
| `Live.positive`, `Live.flat`, `Live.crossing` | Positivity, rigidity of any constant coordinate and the two-sided I comparison |
| `Levels.low_signal`, `Levels.high_signal`, `Levels.W_signal` | The differentiated identities for $B,C,W$ |
| `Levels.crossing_all` | Both signs in all four components |
| `isolate`, `live_limit`, `varies_limit`, `uniform_test` | Compactness, noncollapse and uniformity |
| `inside_all`, `oscillation`, `ae_oscillation`, `dichotomy` | Common margins, almost-everywhere oscillation and the exponential alternative |
| `closed_range`, `moving`, `window`, `every_deviation` | Centered time windows and complete limiting solutions |
| `sustain`, `large_iff`, `episodes` | Positive durations and the stated recurring excursions |

The proofs use the exact model and prior AAS foundations by @brightburrow, @Sy-Zhang and @rdrd111, as credited in the imported modules. The independent computation for cycle attraction on the rest of the lower interval is described in [#18259](https://github.com/0thomas/left-to-solve-biology/blob/3cb7cb4c0698041d6fe8fa82d5cf8302eb89dd27/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-8.md).

## Reproduction

Save this note as `note10.md` in a fresh directory, with a prepared biology checkout at `biology/` or a symlink to one. Use Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` from [the pinned checkout](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5). The four downloads below are earlier immutable notes. The reconstruction uses the earlier proofs as recorded in #18198 and #18277. It verifies each source hash before writing the corresponding file. Read all code before running it.

```sh
set -eu
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/9503d61c3025e866e58ddb72b919dc48ac51b216/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md' -o note2.md
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md' -o note3.md
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md' -o note6.md
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/b10a269bbd0592739226c4e077b821b304df5fed/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-9.md' -o note9.md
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
sums={'AAS.lean': 'bb8313b2c2e141804bb231de24eb1f3498160f48b6fbe24584265acfce113d2c', 'AASSaddle.lean': '1d6c4171ed6cb0e6d9980e4455ff5cd763ed04f45425a78a6b753b72da1e5999', 'AASOscillation.lean': 'f62d6f8f6f39e116fca81d7c556c830a8181817bb05b2714bba21534414a24ea'}
out=Path('onset')
out.mkdir()
for name,expected in sums.items():
    if name=='AASSaddle.lean':
        note=Path('note9.md').read_bytes()
    if name=='AASOscillation.lean':
        note=Path('note10.md').read_bytes()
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
  for m in AAS AASSaddle AASOscillation
  do
    lake env lean -t0 -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false \
      -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
  LEAN_NUM_THREADS=1 lake env leanchecker --fresh --verbose AASOscillation
)
```

There should be 75, 101 and 111 axiom reports respectively, using only `propext`, `Classical.choice` and `Quot.sound` or fewer. Independent review of the statements and replay is requested.


### File `AASOscillation.lean`

```lean
import AASSaddle

/-!
# Oscillations in every component below the AAS threshold

By @0thomas with Codex (GPT-6). This file depends only on AASSaddle and AAS.
No step of the numerical return calculation is used.

* Osc.Levels.crossing_all puts the positive equilibrium strictly between the
  extrema of each component on a nontrivial compact positive invariant set.
* Osc.oscillation, Osc.ae_oscillation and Osc.dichotomy give the global
  alternatives. Osc.episodes locates time intervals of recurring excursions.
* Osc.every_deviation gives a window for every prescribed positive distance.
  The margins can be fixed on arbitrary compact parameter subsets of (0,N₀).

Signs in the I comparison build on the stationary-extremum argument in
@rdrd111's PR #1126. The proof uses the parameterization, compactness,
flow comparison and spectral results of the two imported modules.
-/
set_option format.width 180

/-! Extremal identities on any compact set traversed by complete pieces of trajectories. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {F G : State → ℝ} {z : State} {i : Fin 4}

theorem top (k : Sweep N K)
    (der : ∀ {y : Path}, IsSolution N y → HasDerivAt (fun t => F (y t)) (G (y 1)) 1)
    (hz : z ∈ K) (hm : ∀ w ∈ K, F w ≤ F z) : G z = 0 := by
  obtain ⟨y,h,rfl,w⟩ := k.pass z hz
  have he : IsLocalMax (fun t => F (y t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact hm _ (w t ht.le)
  exact he.hasDerivAt_eq_zero (der h)

theorem low (k : Sweep N K)
    (der : ∀ {y : Path}, IsSolution N y → HasDerivAt (fun t => F (y t)) (G (y 1)) 1)
    (hz : z ∈ K) (hm : ∀ w ∈ K, F z ≤ F w) : G z = 0 := by
  obtain ⟨y,h,rfl,w⟩ := k.pass z hz
  have he : IsLocalMin (fun t => F (y t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact hm _ (w t ht.le)
  exact he.hasDerivAt_eq_zero (der h)

theorem stop (k : Sweep N K) (hz : z ∈ K) (hm : ∀ w ∈ K, w i ≤ z i) :
    rhs N z i = 0 :=
  top (F:=fun a => a i) (G:=fun a => rhs N a i) k (fun h => sol_d h zero_lt_one i) hz hm

theorem hi (k : Sweep N K) (i : Fin 4) :
    ∃ z ∈ K, rhs N z i = 0 ∧ ∀ w ∈ K, w i ≤ z i := by
  obtain ⟨v,hv,m⟩ := k.compact.exists_isMaxOn k.ne (continuous_apply i).continuousOn
  exact ⟨v,hv,stop k hv (fun _ hw => m hw),fun _ hw => m hw⟩

theorem lo (k : Sweep N K) (i : Fin 4) :
    ∃ z ∈ K, rhs N z i = 0 ∧ ∀ w ∈ K, z i ≤ w i := by
  obtain ⟨v,hv,m⟩ := k.compact.exists_isMinOn k.ne (continuous_apply i).continuousOn
  have g : rhs N v i = 0 :=
    low (F:=fun a => a i) (G:=fun a => rhs N a i) k (fun h => sol_d h zero_lt_one i)
      hv (fun _ h => m h)
  exact ⟨v,hv,g,fun _ h => m h⟩

theorem packed {b : ℝ} (hb : 0 < b) (hu : b < 1) {y : Path} (h : IsSolution (nw b) y) :
    HasDerivAt (fun t => size (y t)) (Entry.load4 (Entry.rhs b (Entry.encode (y 1)))) 1 := by
  have d := (Entry.encode_forward hb hu h 1 zero_le_one).hasDerivAt (Ici_mem_nhds zero_lt_one)
  have e := hasDerivAt_pi.mp d
  exact (((e 0).add ((e 1).const_mul kk)).add ((e 2).const_mul kk)).add
    ((e 3).const_mul (kk/10))

theorem bounded (k : Sweep N K) (hn : N ∈ Ioo (0:ℝ) δ_V) : K ⊆ box 2 := by
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn.1 hn.2
  obtain ⟨v,hv,m⟩ := k.compact.exists_isMaxOn k.ne size_cont.continuousOn
  have e := top (F:=size) (G:=fun z => Entry.load4 (Entry.rhs b (Entry.encode z)))
    k (fun h => packed hb hu h) hv (fun _ h => m h)
  have l := Entry.load_control hb hu (x:=Entry.encode v)
    (fun i => div_nonneg (k.nonneg hv i) (Entry.factor_pos i).le)
  intro z hz
  refine ⟨k.nonneg hz,(show size z ≤ size v from m hz).trans ?_⟩
  unfold size
  linarith only [e,l]

end
end AGlob.Basin.Osc

/-! A uniform lower bound independent of the size and position of the initial state. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N B : ℝ} {K : Set State} {z : State}

structure Live (N : ℝ) (K : Set State) : Prop extends Sweep N K where
  param : N ∈ Ioo (0:ℝ) δ_V
  present : ∀ z ∈ K, 0 < U z

namespace Live
variable (h : Live N K)

theorem fits (h : Live N K) : K ⊆ box 2 := bounded h.toSweep h.param

theorem floor (hb : B < δ_V) : ∃ d > 0, ∀ {N : ℝ} {K : Set State}, Live N K →
    N ≤ B → ∀ z ∈ K, d ≤ barrier z := by
  let f (z : State) := 1 - B/δ_V - U z * (1 + 5000 * V z)
  let g (z : State) := max (barrier z) (f z)
  have cg : Continuous g := barrier_cont.max (by unfold f U V; fun_prop)
  have hzero : (0 : State) ∈ box 2 := by
    refine ⟨fun _ => le_rfl,?_⟩
    norm_num [size,Entry.encode,Entry.load4]
  obtain ⟨z,hz,hmin⟩ := (box_compact 2).exists_isMinOn ⟨_,hzero⟩ cg.continuousOn
  have hd : 0 < g z := by
    rcases (show 0 ≤ U z from hz.1 0).eq_or_lt with he|hp
    · have hδ : 0 < δ_V := by norm_num [δ_V]
      apply lt_max_of_lt_right
      simpa [f,← he] using sub_pos.mpr ((div_lt_one hδ).mpr hb)
    · exact lt_max_of_lt_left (mul_pos hp (Real.exp_pos _))
  refine ⟨g z,hd,?_⟩
  intro N K h hn x hx
  obtain ⟨y,hy,hy'⟩ := h.compact.exists_isMinOn h.ne barrier_cont.continuousOn
  have e := low (F:=barrier) (G:=fun w => barrier w * rate N w) h.toSweep
    (fun s => barrier_deriv s zero_lt_one) hy (fun _ hw => hy' hw)
  have r : rate N y = 0 := (mul_eq_zero.mp e).resolve_left
    (mul_pos (h.present y hy) (Real.exp_pos _)).ne'
  have p : 0 < barrier y := mul_pos (h.present y hy) (Real.exp_pos _)
  have e' : g y = barrier y := max_eq_left ((rate_lb (h.nonneg hy) hn).trans (r.le.trans p.le))
  exact (show g z ≤ g y from hmin (h.fits hy)).trans (e'.le.trans (hy' hx))

theorem inner (hb : B < δ_V) : ∃ D : Set State, IsCompact D ∧ (∀ z ∈ D, 0 < U z) ∧
    ∀ {N K}, Live N K → N ≤ B → K ⊆ D := by
  obtain ⟨d,hd,f⟩ := floor hb
  refine ⟨box 2 ∩ {z | d ≤ barrier z},(box_compact _).inter_right
    (isClosed_le continuous_const barrier_cont),?_,fun h a _ m => ⟨h.fits m,f h a _ m⟩⟩
  intro z hz
  have q : 0 < U z * Real.exp (-penalty z) := hd.trans_le hz.2
  exact pos_of_mul_pos_left q (Real.exp_pos _).le

theorem positive (h : Live N K) (hz : z ∈ K) : InPosOrthant z := by
  have v (x : State) (hx : x ∈ K) : 0 < V x := by
    obtain ⟨y,hy,e,l⟩ := lo h.toSweep 3
    have a := h.param.1
    have b := h.nonneg hy 1
    change 0 < x 3
    simp [rhs,α,δ_I,δ_V,I,V] at e
    linarith only [a,b,e,l x hx]
  have i (x : State) (hx : x ∈ K) : 0 < I x := by
    obtain ⟨y,hy,e,l⟩ := lo h.toSweep 1
    have j : 0 < y 1 := by
      by_contra! p
      have u : I y = 0 := le_antisymm p (h.nonneg hy 1)
      simp [rhs,u,(mul_pos (h.present _ hy) (v _ hy)).ne'] at e
    exact j.trans_le (l x hx)
  intro j
  fin_cases j
  · exact h.present _ hz
  · exact i _ hz
  · obtain ⟨y,hy,e,l⟩ := lo h.toSweep 2
    have a : 0 < y 1 := i _ hy
    simp [rhs,c,δ_E,I,E] at e
    change 0 < z 2
    linarith only [a,e,l z hz]
  · exact v _ hz

end Live

end
end AGlob.Basin.Osc

/-! Simultaneously differentiate at an extremum over a product of two copies of a limit set. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State}
  {F G : State → State → ℝ} {x y : State}

def PairDeriv (N : ℝ) (F G : State → State → ℝ) : Prop :=
  ∀ {u v : Path}, IsSolution N u → IsSolution N v →
    HasDerivAt (fun t => F (u t) (v t)) (G (u 1) (v 1)) 1

theorem pair_top (k : Sweep N K) (d : PairDeriv N F G)
    (hx : x ∈ K) (hy : y ∈ K) (hm : ∀ z ∈ K, ∀ w ∈ K, F z w ≤ F x y) : G x y = 0 := by
  obtain ⟨u,h,rfl,a⟩ := k.pass x hx
  obtain ⟨v,i,rfl,b⟩ := k.pass y hy
  have he : IsLocalMax (fun t => F (u t) (v t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact hm _ (a t ht.le) _ (b t ht.le)
  exact he.hasDerivAt_eq_zero (d h i)

theorem peak (k : Sweep N K) (cF : Continuous (Function.uncurry F)) (d : PairDeriv N F G) :
    ∃ x ∈ K, ∃ y ∈ K, G x y = 0 ∧ ∀ z ∈ K, ∀ w ∈ K, F z w ≤ F x y := by
  obtain ⟨⟨x,y⟩,⟨hx,hy⟩,g⟩ := (k.compact.prod k.compact).exists_isMaxOn
    (k.ne.prod k.ne) cF.continuousOn
  have h : ∀ z ∈ K, ∀ w ∈ K, F z w ≤ F x y :=
    fun z hz w hw => g (show (z,w) ∈ K ×ˢ K from ⟨hz,hw⟩)
  exact ⟨_,hx,_,hy,pair_top k d hx hy h,h⟩

theorem pair_flat (k : Sweep N K) (cF : Continuous (Function.uncurry F)) (d : PairDeriv N F G)
    (h : ∀ x ∈ K, ∀ y ∈ K, G x y = 0 → F x y = 0) :
    ∀ x ∈ K, ∀ y ∈ K, G x y = 0 := by
  obtain ⟨u,hu,v,hv,e,b⟩ := peak k cF d
  have g : PairDeriv N (fun x y => -F x y) (fun x y => -G x y) :=
    fun a b => (d a b).neg
  obtain ⟨r,hr,s,hs,w,m⟩ := peak (F:=fun x y => -F x y) (G:=fun x y => -G x y) k cF.neg g
  have c := h _ hu _ hv e
  have j := h _ hr _ hs (neg_eq_zero.mp w)
  intro x hx y hy
  refine pair_top k d hx hy ?_
  intro z hz t ht
  linarith only [c,j,b _ hz _ ht,m _ hx _ hy]

end
end AGlob.Basin.Osc

/-! An isolating neighborhood for all parameters, from the strict two-point estimate at one equilibrium. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

open Saddle
variable {M N : ℝ} {K : Set State} {p : State} {J : MatR}

theorem strict_step (r : Splitting J) (z v : State)
    (h : ‖v-block r.s r.t r.a r.w z‖ ≤ (r.tol/2)*‖z‖) (e : slope z v = 0) : z = 0 := by
  let b := block r.s r.t r.a r.w z
  have g : ‖(v+v-b)-b‖ ≤ r.tol * ‖z‖ := by
    rw [show v+v-b-b = (v-b)+(v-b) by abel]
    exact (norm_add_le _ _).trans ((add_le_add h h).trans (le_of_eq (by ring)))
  have a : 0 ≤ slope z (v+v-b) := r.step _ _ g
  have main : 8 * r.tol * ‖z‖^2 ≤ slope z b :=
    (mul_le_mul_of_nonneg_left (norm_sq z) (mul_nonneg (by norm_num) r.positive.le)).trans
      (r.linear_lower z)
  by_contra n
  have f := mul_pos (mul_pos (by norm_num : (0:ℝ) < 8) r.positive)
    (pow_pos (norm_pos_iff.mpr n) 2)
  simp only [Saddle.slope,Pi.add_apply,Pi.sub_apply] at a e main
  linarith only [a,e,main,f]

theorem constant_diff (N P : ℝ) (x y : State) :
    rhs P x - rhs P y = rhs N x - rhs N y := by
  funext i
  fin_cases i <;> simp [rhs]
  ring

theorem strict_zone (r : Splitting (jacobian p)) (N : ℝ) :
    ∃ V ∈ 𝓝 p, ∀ P : ℝ, ∀ z ∈ V, ∀ y ∈ V,
      slope (r.C z - r.C y) (r.C (rhs P z) - r.C (rhs P y)) = 0 → z = y := by
  have ds := (Spectral.smooth N).hasStrictFDerivAt (x:=r.C.symm (r.C p)) (by simp)
  have f := r.C.hasStrictFDerivAt.comp (r.C p)
    (ds.comp (r.C p) r.C.symm.hasStrictFDerivAt)
  have d := f.isLittleO.def (half_pos r.positive)
  obtain ⟨e,he,h⟩ := Metric.eventually_nhds_iff.mp d
  refine ⟨r.C ⁻¹' Metric.ball (r.C p) e,r.C.continuous.continuousAt.preimage_mem_nhds
    (Metric.ball_mem_nhds _ he),?_⟩
  intro P z hz y hy u
  rw [←map_sub r.C (rhs P z) (rhs P y),constant_diff N P,map_sub] at u
  have q := h (y:=(r.C z,r.C y)) (max_lt hz hy)
  simp only [ContinuousLinearMap.comp_apply,ContinuousLinearEquiv.coe_coe,
    ContinuousLinearEquiv.symm_apply_apply,Spectral.jacobian_deriv,r.eq,
    ContinuousLinearEquiv.apply_symm_apply] at q
  exact r.C.injective (sub_eq_zero.mp (strict_step r _ _ q u))

theorem isolate (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) :
    ∃ V ∈ 𝓝 p, ∀ {P K}, Sweep P K → K ⊆ V → K.Subsingleton := by
  obtain ⟨r⟩ := splitting m l u hp
  obtain ⟨V,hV,d⟩ := strict_zone r N
  refine ⟨V,hV,?_⟩
  intro P K k h
  let F (x y : State) := Q (r.C x - r.C y)
  let G (x y : State) := slope (r.C x-r.C y) (r.C (rhs P x)-r.C (rhs P y))
  have g : PairDeriv P F G := fun a b => r.along a b zero_lt_one
  have cF : Continuous (Function.uncurry F) :=
    contQ.comp ((r.C.continuous.comp continuous_fst).sub (r.C.continuous.comp continuous_snd))
  have j := pair_flat k cF g (fun x hx y hy e => by
    rw [d P _ (h hx) _ (h hy) e]
    simp [F,Q])
  exact fun _ hx _ hy => d P _ (h hx) _ (h hy) (j _ hx _ hy)

end
end AGlob.Basin.Osc

/-! Differences of the two stable filters control variations of every coordinate. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State}
def spread (x y : State) :=
  (α*δ_I)*(E x-E y)^2 + c*(V x-V y)^2

def power (N : ℝ) (x y : State) :=
  (α*δ_I)*(2*(E x-E y)*(rhs N x 2-rhs N y 2)) +
    c*(2*(V x-V y)*(rhs N x 3-rhs N y 3))

theorem spread_deriv : PairDeriv N spread (power N) := by
  intro u v a b
  have d (i : Fin 4) := ((sol_d a zero_lt_one i).sub (sol_d b zero_lt_one i)).fun_pow 2
  convert ((d 2).const_mul (α*δ_I)).add ((d 3).const_mul c) using 1 <;> try rfl
  norm_num [power,E,V]

theorem balance (x y : State) :
    power N x y = 2*α*δ_I*c*((I x-I y)*((E x-E y)+(V x-V y))) -
      (2*α*δ_I*δ_E*(E x-E y)^2 + 2*c*δ_V*(V x-V y)^2) := by
  simp [power,rhs]
  ring

theorem no_spread {x y : State} (h : power N x y = 0)
    (g : (I x-I y)*((E x-E y)+(V x-V y)) ≤ 0) : spread x y = 0 := by
  rw [balance] at h
  norm_num [α,δ_I,δ_E,c,δ_V] at h
  unfold spread
  norm_num [α,δ_I,c]
  linarith only [h,g,sq_nonneg (E x-E y),sq_nonneg (V x-V y)]

def Flat (K : Set State) (i : Fin 4) := ∀ z ∈ K, ∀ w ∈ K, z i = w i

namespace Live
theorem filters (k : Live N K)
    (h : ∀ x ∈ K, ∀ y ∈ K, (I x-I y)*((E x-E y)+(V x-V y)) ≤ 0) :
    Flat K 2 ∧ Flat K 3 := by
  have cf : Continuous (Function.uncurry spread) := by
    unfold Function.uncurry spread E V
    fun_prop
  obtain ⟨x,hx,y,hy,d,b⟩ := peak k.toSweep cf spread_deriv
  have g : ∀ z ∈ K, ∀ w ∈ K, E z = E w ∧ V z = V w := by
    intro z hz w hw
    have e := b z hz w hw
    rw [no_spread d (h _ hx _ hy)] at e
    norm_num [spread,α,δ_I,c] at e
    have a : (E z-E w)^2 = 0 := by linarith only [e,sq_nonneg (E z-E w),sq_nonneg (V z-V w)]
    have j : (V z-V w)^2 = 0 := by linarith only [e,a,sq_nonneg (V z-V w)]
    exact ⟨sub_eq_zero.mp (sq_eq_zero_iff.mp a),sub_eq_zero.mp (sq_eq_zero_iff.mp j)⟩
  exact ⟨fun _ a _ b => (g _ a _ b).1,fun _ a _ b => (g _ a _ b).2⟩

theorem gain_eq (k : Live N K) {x : State} (hx : x ∈ K) (e : rhs N x 0 = 0) :
    1 - I x - U x - V x - E x = 0 := by
  apply (mul_eq_zero.mp (show U x * (1-I x-U x-V x-E x) = 0 from ?_)).resolve_left
    (k.present x hx).ne'
  simp only [rhs] at e
  linarith only [e]

theorem if_flat_U (k : Live N K) (h : Flat K 0) : Flat K 2 ∧ Flat K 3 := by
  apply k.filters
  intro x hx y hy
  have f (z : State) (hz : z ∈ K) := k.gain_eq hz (stop k.toSweep hz
    (fun _ hw => (h _ hw _ hz).le))
  have a : U x = U y := h _ hx _ hy
  have e : (E x-E y)+(V x-V y) = -(I x-I y) := by linarith only [f x hx,f y hy,a]
  rw [e,mul_neg,←sq]
  exact neg_nonpos.mpr (sq_nonneg _)

theorem if_flat_I (k : Live N K) (h : Flat K 1) : Flat K 2 ∧ Flat K 3 := by
  apply k.filters
  intro x hx y hy
  rw [show I x = I y from h _ hx _ hy,sub_self,zero_mul]
end Live

end
end AGlob.Basin.Osc

/-! A constant value of any one component forces the whole invariant set to be a singleton. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {x p : State} {j : Fin 4}

theorem unique_eq (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsPosEquilibrium N x)
    (hp : IsPosEquilibrium N p) : x = p := by
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn.1 hn.2
  exact (eq_unique hb hu hx).trans (eq_unique hb hu hp).symm

namespace Live

theorem frozen (k : Live N K) (f : Flat K j) (hx : x ∈ K) : rhs N x j = 0 :=
  stop k.toSweep hx (fun _ hw => (f _ hw _ hx).le)

theorem from_E (k : Live N K) (f : Flat K 2) : Flat K 1 := by
  intro x hx y hy
  have a := k.frozen f hx
  have b := k.frozen f hy
  simp [rhs,c,δ_E,I,E] at a b
  linarith only [a,b,f x hx y hy]

theorem from_V (k : Live N K) (f : Flat K 3) : Flat K 1 := by
  intro x hx y hy
  have a := k.frozen f hx
  have b := k.frozen f hy
  simp [rhs,α,δ_I,δ_V,I,V] at a b
  linarith only [a,b,f x hx y hy]

theorem collapse (k : Live N K) (f : Flat K j) : K.Subsingleton := by
  have f1 : Flat K 1 := by
    fin_cases j
    · exact k.from_E (k.if_flat_U f).1
    · exact f
    · exact k.from_E f
    · exact k.from_V f
  obtain ⟨f2,f3⟩ := k.if_flat_I f1
  intro x hx y hy
  have a := k.frozen f1 hx
  have b := k.frozen f1 hy
  have w : V x = V y := f3 _ hx _ hy
  have z : I x = I y := f1 _ hx _ hy
  have r : E x = E y := f2 _ hx _ hy
  simp only [rhs,w,z,r] at a b
  have e : U x = U y := mul_right_cancel₀ (show 0 < V y from k.positive hy 3).ne'
    (by linarith only [a,b])
  funext i
  fin_cases i
  · exact e
  · exact z
  · exact r
  · exact w

theorem equilibrium (k : Live N K) (h : K.Subsingleton) (hx : x ∈ K) : IsPosEquilibrium N x := by
  refine ⟨k.positive hx,?_⟩
  funext i
  exact k.frozen (j:=i) (fun _ a _ b => congrFun (h a b) i) hx

theorem flat (k : Live N K) (f : Flat K j) : ∃ p, IsPosEquilibrium N p ∧ K = {p} := by
  obtain ⟨p,hp⟩ := k.ne
  have h := k.collapse f
  exact ⟨p,k.equilibrium h hp,Subset.antisymm
    (fun _ a => mem_singleton_iff.mpr (h a hp)) (singleton_subset_iff.mpr hp)⟩

end Live

end
end AGlob.Basin.Osc

/-! At stationary extrema the ratios V/I and the bounds on the other components reinforce each other. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {x p : State}

theorem each_eq (a : IsPosEquilibrium N p) (j : Fin 4) : rhs N p j = 0 := congrFun a.2 j

theorem point (hn : N ∈ Ioo (0:ℝ) δ_V) (a : IsPosEquilibrium N p) : Live N {p} :=
  ⟨Sweep.singleton a,hn,by rintro _ rfl; exact a.1 0⟩

theorem ratios {x y : State} (hx : InPosOrthant x) (hy : InPosOrthant y)
    (a : rhs N x 1 = 0) (b : rhs N y 1 = 0) (u : U x ≤ U y) (e : E y ≤ E x) :
    V y*I x ≤ V x*I y := by
  apply le_of_mul_le_mul_left _ (show 0 < U y from hy 0)
  have f : U x * V x ≤ U y * V x := mul_le_mul_of_nonneg_right u (hx 3).le
  have g : E y * I x ≤ E x * I x := mul_le_mul_of_nonneg_right e (hx 1).le
  simp only [rhs,γ] at a b
  linarith only [congrArg (fun s => s * I y) a,congrArg (fun s => s * I x) b,
    mul_le_mul_of_nonneg_right f (show 0 ≤ I y from (hy 1).le),
    mul_le_mul_of_nonneg_right g (show 0 ≤ I y from (hy 1).le)]

theorem inputs {x y : State} (hn : 0 < N) (hx : InPosOrthant x) (hy : InPosOrthant y)
    (a : δ_V*V x ≤ N + α*δ_I*I x) (b : N + α*δ_I*I y ≤ δ_V*V y)
    (q : V y*I x ≤ V x*I y) : I x ≤ I y := by
  apply le_of_mul_le_mul_left _ hn
  linarith only [mul_le_mul_of_nonneg_right a (show 0 ≤ I y from (hy 1).le),
    mul_le_mul_of_nonneg_right b (show 0 ≤ I x from (hx 1).le),
    mul_le_mul_of_nonneg_left q (by norm_num [δ_V] : 0 ≤ δ_V)]

namespace Live

theorem above (k : Live N K) (hp : IsPosEquilibrium N p)
    (h : ∀ x ∈ K, I p ≤ I x) :
    ∀ x ∈ K, E p ≤ E x ∧ V p ≤ V x ∧ U x ≤ U p := by
  obtain ⟨y,hy,b,m⟩ := lo k.toSweep 2
  obtain ⟨z,hz,d,l⟩ := lo k.toSweep 3
  have a := each_eq hp 2
  have f := each_eq hp 3
  have e (x : State) (hx : x ∈ K) : E p ≤ E x := by
    have j : p 1 ≤ y 1 := h _ hy
    simp [rhs,E,I,c,δ_E] at a b
    unfold E
    linarith only [a,b,j,m _ hx]
  have v (x : State) (hx : x ∈ K) : V p ≤ V x := by
    have j : p 1 ≤ z 1 := h _ hz
    simp [rhs,V,I,α,δ_I,δ_V] at d f
    unfold V
    linarith only [d,f,j,l _ hx]
  obtain ⟨w,hw,g,t⟩ := hi k.toSweep 0
  have i := (point k.param hp).gain_eq (mem_singleton _) (each_eq hp 0)
  intro x hx
  refine ⟨e x hx,v x hx,le_trans (t _ hx) ?_⟩
  change U w ≤ U p
  linarith only [i,k.gain_eq hw g,h _ hw,e _ hw,v _ hw]

theorem below (k : Live N K) (hp : IsPosEquilibrium N p)
    (h : ∀ x ∈ K, I x ≤ I p) :
    ∀ x ∈ K, E x ≤ E p ∧ V x ≤ V p ∧ U p ≤ U x := by
  obtain ⟨y,hy,b,m⟩ := hi k.toSweep 2
  obtain ⟨z,hz,d,l⟩ := hi k.toSweep 3
  have a := each_eq hp 2
  have f := each_eq hp 3
  have e (x : State) (hx : x ∈ K) : E x ≤ E p := by
    have j : y 1 ≤ p 1 := h _ hy
    simp [rhs,E,I,c,δ_E] at a b
    unfold E
    linarith only [a,b,j,m _ hx]
  have v (x : State) (hx : x ∈ K) : V x ≤ V p := by
    have j : z 1 ≤ p 1 := h _ hz
    simp [rhs,V,I,α,δ_I,δ_V] at d f
    unfold V
    linarith only [d,f,j,l _ hx]
  obtain ⟨w,hw,g,t⟩ := lo k.toSweep 0
  have i := (point k.param hp).gain_eq (mem_singleton _) (each_eq hp 0)
  intro x hx
  refine ⟨e x hx,v x hx,le_trans ?_ (t _ hx)⟩
  change U p ≤ U w
  linarith only [i,k.gain_eq hw g,h _ hw,e _ hw,v _ hw]

end Live

end
end AGlob.Basin.Osc

/-! Both directions of crossing in the infected component on every nontrivial positive sweep. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {x p : State}

namespace Live

theorem upper_input (k : Live N K) (hx : x ∈ K) (b : ∀ w ∈ K, w 1 ≤ x 1) :
    δ_V * V x ≤ N + α*δ_I*I x := by
  obtain ⟨z,hz,e,h⟩ := hi k.toSweep 3
  simp [rhs,δ_V,V,α,δ_I,I] at e ⊢
  linarith only [e,h _ hx,b _ hz]

theorem lower_input (k : Live N K) (hx : x ∈ K) (b : ∀ w ∈ K, x 1 ≤ w 1) :
    N + α*δ_I*I x ≤ δ_V * V x := by
  obtain ⟨z,hz,e,h⟩ := lo k.toSweep 3
  simp [rhs,δ_V,V,α,δ_I,I] at e ⊢
  linarith only [e,h _ hx,b _ hz]

theorem crossing (k : Live N K) (hp : IsPosEquilibrium N p) (e : ¬K.Subsingleton) :
    (∃ x ∈ K, I x < I p) ∧ (∃ y ∈ K, I p < I y) := by
  have v : N + α*δ_I*I p = δ_V*V p := sub_eq_zero.mp (each_eq hp 3)
  constructor
  · by_contra! h
    obtain ⟨x,hx,a,b⟩ := hi k.toSweep 1
    obtain ⟨r,_,s⟩ := k.above hp h x hx
    have d := ratios (k.positive hx) hp.1 a (each_eq hp 1) s r
    have l := inputs k.param.1 (k.positive hx) hp.1 (k.upper_input hx b) v.le d
    have f (w : State) (hw : w ∈ K) : w 1 = p 1 := le_antisymm ((b _ hw).trans l) (h _ hw)
    exact e (k.collapse (j:=1) (fun _ m _ n => (f _ m).trans (f _ n).symm))
  · by_contra! h
    obtain ⟨x,hx,a,b⟩ := lo k.toSweep 1
    obtain ⟨r,_,s⟩ := k.below hp h x hx
    have d := ratios hp.1 (k.positive hx) (each_eq hp 1) a s r
    have l := inputs k.param.1 hp.1 (k.positive hx) v.ge (k.lower_input hx b) d
    have f (w : State) (hw : w ∈ K) : w 1 = p 1 := le_antisymm (h _ hw) (l.trans (b _ hw))
    exact e (k.collapse (j:=1) (fun _ m _ n => (f _ m).trans (f _ n).symm))

theorem vary (k : Live N K) (e : ¬K.Subsingleton) (j : Fin 4) :
    ∃ x ∈ K, ∃ y ∈ K, x j < y j := by
  by_contra! a
  exact e (k.collapse (j:=j) (fun _ u _ v => le_antisymm (a _ v _ u) (a _ u _ v)))

end Live

end
end AGlob.Basin.Osc

/-! Compactness of families of compact trajectories, with a varying parameter. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {ι : Type} {K : ι → Set State} {u : Ultrafilter ι}
    {B : Set State} {z : State}

structure Mark (K : ι → Set State) where
  id : ι
  val : State
  mem : val ∈ K id

def many (u : Ultrafilter ι) (K : ι → Set State) : Filter (Mark K) :=
  comap Mark.id (u : Filter ι)

def hull (u : Ultrafilter ι) (K : ι → Set State) :=
  {z | MapClusterPt z (many u K) Mark.val}

theorem run_index : Tendsto (Mark.id (K:=K)) (many u K) u := tendsto_comap

theorem many_ne (u : Ultrafilter ι) (e : ∀ i, (K i).Nonempty) : (many u K).NeBot := by
  choose v h using e
  have t : Tendsto (fun i => (⟨i,v i,h i⟩ : Mark K)) u (many u K) :=
    tendsto_comap_iff.mpr tendsto_id
  exact t.neBot

theorem in_hull {A : Set State} (h : IsClosed A) (b : ∀ i, K i ⊆ A) :
    hull u K ⊆ A := by
  intro z hz
  exact h.mem_of_mapClusterPt hz (Eventually.of_forall (fun i => b _ i.mem))

theorem hull_compact (u : Ultrafilter ι) (h : IsCompact B) (b : ∀ i, K i ⊆ B) :
    IsCompact (hull u K) :=
  h.of_isClosed_subset (isClosed_setOfPred_clusterPt (f:=map Mark.val (many u K)))
    (in_hull h.isClosed b)

theorem hull_ne (u : Ultrafilter ι) (h : IsCompact B) (b : ∀ i, K i ⊆ B)
    (e : ∀ i, (K i).Nonempty) : (hull u K).Nonempty := by
  have : (many u K).NeBot := many_ne u e
  have a : ∀ᶠ i in many u K, i.val ∈ B := Eventually.of_forall (fun i => b _ i.mem)
  obtain ⟨x,_,f⟩ := h.exists_mapClusterPt_of_frequently a.frequently
  exact ⟨x,f⟩

theorem upper (h : IsCompact B) (b : ∀ i, K i ⊆ B)
    {A : Set State} (ha : IsOpen A) (s : hull u K ⊆ A) : ∀ᶠ i in u, K i ⊆ A := by
  have a : ∀ᶠ i in many u K, i.val ∈ B := Eventually.of_forall (fun i => b _ i.mem)
  have f := late_open h a ha (fun _ g => s g)
  obtain ⟨D,d,t⟩ := mem_comap.mp f
  exact (show ∀ᶠ i in u, i ∈ D from d).mono (fun i hi x hx => @t ⟨i,x,hx⟩ hi)

theorem hits (hz : z ∈ hull u K) {A : Set State} (ha : A ∈ 𝓝 z) :
    ∀ᶠ i in u, ∃ x ∈ K i, x ∈ A := by
  apply Ultrafilter.frequently_iff_eventually.mp
  intro no
  obtain ⟨i,hi,j⟩ := ((mapClusterPt_iff_frequently.mp hz _ ha).and_eventually
    (run_index.eventually no)).exists
  exact j ⟨i.val,i.mem,hi⟩

theorem focus {X : Type} [TopologicalSpace X] {C : Set X} (u : Ultrafilter ι)
    (h : IsCompact C) {v : ι → X} (b : ∀ i, v i ∈ C) :
    ∃ z ∈ C, Tendsto v u (𝓝 z) := by
  obtain ⟨z,hz,f⟩ := h.ultrafilter_le_nhds' (u.map v) (show ∀ᶠ i in u, v i ∈ C from
    Eventually.of_forall b)
  exact ⟨z,hz,f⟩

end
end AGlob.Basin.Osc

/-! Limiting sweeps retain positive coordinates and nontriviality strictly below the threshold. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {ι : Type} {K : ι → Set State} {u : Ultrafilter ι}
    {B : Set State} {z : State} {a : ι → ℝ} {M N : ℝ}

theorem sweep_limit (h : ∀ i, Sweep (a i) (K i)) (t : Tendsto a u (𝓝 N))
    (p : N ∈ Ioo (0:ℝ) δ_V) (b : ∀ i, K i ⊆ box 2) : Sweep N (hull u K) := by
  refine ⟨hull_compact u (box_compact _) b,
    hull_ne u (box_compact _) b (fun i => (h i).ne),?_⟩
  intro z hz
  let L := comap Mark.val (𝓝 z) ⊓ many u K
  have : L.NeBot := neBot_inf_comap_iff_map'.mpr hz
  let g := Ultrafilter.of L
  have l : (g : Filter (Mark K)) ≤ L := Ultrafilter.of_le L
  have v : Tendsto (Mark.val (K:=K)) g (𝓝 z) :=
    (tendsto_inf_left tendsto_comap).mono_left l
  have f : (g : Filter (Mark K)) ≤ many u K := l.trans inf_le_right
  have r : Tendsto (Mark.id (K:=K)) g u := run_index.mono_left f
  choose w hw e stay using fun i : Mark K => (h i.id).pass _ i.mem
  obtain ⟨q,hq,c⟩ := focus g (box_compact 2)
    (v:=fun i => w i 0) (fun i => b i.id (stay i 0 le_rfl))
  obtain ⟨y,ey,hy,_,_⟩ := Entry.initial_value p.1 p.2 hq.1
  rw [←ey] at c
  have track (s : ℝ) (hs : 0 ≤ s) : Tendsto (fun i => w i s) g (𝓝 (y s)) :=
    finite_limit (ι:=Mark K) (l:=(g : Filter (Mark K))) (a:=a ∘ Mark.id) (w:=w)
      (x:=y) (N:=N) (t:=s) p hy (t.comp r) c (Eventually.of_forall hw) hs
  refine ⟨y,hy,tendsto_nhds_unique (track 1 zero_le_one)
    (v.congr (fun i => (e i).symm)),?_⟩
  intro s hs
  let A (i : Mark K) : Mark K := ⟨i.id,w i s,stay i s hs⟩
  have k : Tendsto A g (many u K) := tendsto_comap_iff.mpr r
  exact MapClusterPt.of_comp k (track s hs).mapClusterPt

theorem live_limit (h : ∀ i, Live (a i) (K i)) (t : Tendsto a u (𝓝 N))
    (p : N ∈ Ioo (0:ℝ) δ_V) {H : ℝ} (hb : H < δ_V) (b : ∀ i, a i ≤ H) :
    Live N (hull u K) := by
  obtain ⟨D,c,g,r⟩ := Live.inner hb
  refine ⟨sweep_limit (fun i => (h i).toSweep) t p (fun i => (h i).fits),p,?_⟩
  exact fun _ w => g _ (in_hull c.isClosed (fun i => r (h i) (b i)) w)

theorem varies_limit (m : IsHopfThreshold M) (l : 0 < N) (r : N < M)
    (h : ∀ i, Live (a i) (K i)) (e : ∀ i, ¬(K i).Subsingleton) :
    Live N (hull u K) → ¬(hull u K).Subsingleton := by
  intro k q
  obtain ⟨p,hp⟩ := k.ne
  obtain ⟨V,hV,d⟩ := isolate m l r (k.equilibrium q hp)
  have g : hull u K ⊆ interior V := fun x hx => by
    rw [q hx hp]
    exact mem_interior_iff_mem_nhds.mpr hV
  obtain ⟨i,hi⟩ := (upper (box_compact 2) (fun i => (h i).fits) isOpen_interior g).exists
  exact e i (d (h i).toSweep (hi.trans interior_subset))

end
end AGlob.Basin.Osc

/-! Uniform positive margins of continuous observables on all nontrivial compact limit sets. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {ι : Type} {a : ι → ℝ} {M N : ℝ} {u : Ultrafilter ι}

theorem point_focus (m : IsHopfThreshold M) (l : 0 < N) (r : N < M)
    (t : Tendsto a u (𝓝 N)) (b : ∀ i, a i ∈ Ioo (0:ℝ) M)
    {p : ι → State} (h : ∀ i, IsPosEquilibrium (a i) (p i)) :
    ∃ z, IsPosEquilibrium N z ∧ Tendsto p u (𝓝 z) := by
  let S (i : ι) := ({p i} : Set State)
  have f (i : ι) : Live (a i) (S i) := point ⟨(b i).1,(b i).2.trans m.2.1⟩ (h i)
  have k := live_limit f t ⟨l,r.trans m.2.1⟩ m.2.1 (fun i => (b i).2.le)
  have g (z : State) (hz : z ∈ hull u S) : Tendsto p u (𝓝 z) := by
    intro A hA
    change ∀ᶠ i in u, p i ∈ A
    filter_upwards [hits hz hA] with i hi
    obtain ⟨w,hw,q⟩ := hi
    rw [show w = p i from mem_singleton_iff.mp hw] at q
    exact q
  obtain ⟨z,hz⟩ := k.ne
  exact ⟨z,k.equilibrium (fun _ x _ y => tendsto_nhds_unique (g _ x) (g _ y)) hz,g _ hz⟩

abbrev Test := State × State × State → ℝ

theorem uniform_test {J : Set ℝ} (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) (F : Test) (cF : Continuous F)
    (good : ∀ {N p K}, N ∈ J → IsPosEquilibrium N p → Live N K →
      ¬K.Subsingleton → ∃ x ∈ K, ∃ y ∈ K, 0 < F (p,x,y)) :
    ∃ d > (0:ℝ), ∀ {N p K}, N ∈ J → IsPosEquilibrium N p → Live N K →
      ¬K.Subsingleton → ∃ x ∈ K, ∃ y ∈ K, d < F (p,x,y) := by
  by_contra! no
  let ε (n : ℕ) := 1/((n:ℝ)+1)
  have bad (n : ℕ) := no (ε n) (by unfold ε;positivity)
  choose a p K b eq h e fail using bad
  let u := Ultrafilter.of (atTop : Filter ℕ)
  obtain ⟨N,hN,t⟩ := focus u cJ (v:=a) b
  obtain ⟨l,r⟩ := inside hN
  obtain ⟨z,hz,lim⟩ := point_focus m l r t (fun i => inside (b i)) eq
  have k := live_limit h t ⟨l,r.trans m.2.1⟩ m.2.1 (fun i => (inside (b i)).2.le)
  have g := varies_limit m l r h (fun i => (e i).not_subsingleton) k
  obtain ⟨x,hx,y,hy,f⟩ := good hN hz k g
  let β := F (z,x,y)/2
  have w : β < F (z,x,y) := half_lt_self f
  obtain ⟨ρ,hr,s⟩ := Metric.eventually_nhds_iff.mp
    (cF.continuousAt.eventually (eventually_gt_nhds w))
  have pe : Tendsto ε u (𝓝 0) :=
    (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜:=ℝ)).mono_left (Ultrafilter.of_le _)
  obtain ⟨n,⟨⟨⟨i,hi,xi⟩,j,hj,yj⟩,cl⟩,sm⟩ :=
    ((((hits hx (Metric.ball_mem_nhds _ hr)).and (hits hy (Metric.ball_mem_nhds _ hr))).and
      (lim.eventually (Metric.ball_mem_nhds _ hr))).and
        (pe.eventually (eventually_lt_nhds (half_pos f)))).exists
  have near : dist (p n,i,j) (z,x,y) < ρ := max_lt cl (max_lt xi yj)
  exact (not_lt.mpr (fail n i hi j hj)) (sm.trans (s near))

end
end AGlob.Basin.Osc

/-! Transfer of a common excursion width from compact limits to arbitrarily late trajectory values. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {K : Set State} {x : Path} {p : State} {J : Set ℝ}

theorem omega_live (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (h0 : 0 < U (x 0)) :
    Live N (omega4 x) :=
  ⟨sweep_omega hn hx,hn,fun _ hz => omega_pos hn hx h0 hz⟩

theorem omega_varies (h : Live N (omega4 x)) (hx : IsSolution N x) (hp : IsPosEquilibrium N p)
    (nt : ¬Tendsto x atTop (𝓝 p)) : ¬(omega4 x).Subsingleton := by
  intro s
  obtain ⟨B,hB,f⟩ := sol_box hx
  exact nt (hB.tendsto_nhds_of_unique_mapClusterPt ((eventually_ge_atTop 0).mono f)
    (fun _ _ hz => unique_eq h.param (h.equilibrium s hz) hp))

def Fluctuates (x : Path) (j : Fin 4) (q d : ℝ) : Prop :=
  (∃ᶠ t in atTop, x t j < q-d) ∧ (∃ᶠ t in atTop, q+d < x t j)

theorem fluctuate {z w : State} {j : Fin 4} {q d : ℝ} (a : z ∈ omega4 x) (b : w ∈ omega4 x)
    (l : z j < q-d) (r : q+d < w j) : Fluctuates x j q d :=
  ⟨a.frequently ((continuous_apply j).continuousAt.eventually (eventually_lt_nhds l)),
    b.frequently ((continuous_apply j).continuousAt.eventually (eventually_gt_nhds r))⟩

end
end AGlob.Basin.Osc

/-! Differentiable scalar functions along a sweep and their stationary values. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State} {F G : State → ℝ}

structure Signal (N : ℝ) (K : Set State) (F G : State → ℝ) : Prop where
  cont : ContinuousOn F K
  der : ∀ {y : Path}, IsSolution N y → y 1 ∈ K → HasDerivAt (fun t => F (y t)) (G (y 1)) 1

namespace Signal

theorem at_high (h : Signal N K F G) (k : Live N K)
    (hz : z ∈ K) (hm : ∀ w ∈ K, F w ≤ F z) : G z = 0 := by
  obtain ⟨y,a,rfl,w⟩ := k.pass z hz
  have he : IsLocalMax (fun t => F (y t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact hm _ (w t ht.le)
  exact he.hasDerivAt_eq_zero (h.der a hz)

theorem at_low (h : Signal N K F G) (k : Live N K)
    (hz : z ∈ K) (hm : ∀ w ∈ K, F z ≤ F w) : G z = 0 := by
  obtain ⟨y,a,rfl,w⟩ := k.pass z hz
  have he : IsLocalMin (fun t => F (y t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact hm _ (w t ht.le)
  exact he.hasDerivAt_eq_zero (h.der a hz)

theorem high (h : Signal N K F G) (k : Live N K) :
    ∃ z ∈ K, G z = 0 ∧ ∀ w ∈ K, F w ≤ F z := by
  obtain ⟨z,hz,g⟩ := k.compact.exists_isMaxOn k.ne h.cont
  exact ⟨_,hz,h.at_high k hz (fun _ hw => g hw),fun _ hw => g hw⟩

theorem lower (h : Signal N K F G) (k : Live N K) :
    ∃ z ∈ K, G z = 0 ∧ ∀ w ∈ K, F z ≤ F w := by
  obtain ⟨z,hz,g⟩ := k.compact.exists_isMinOn k.ne h.cont
  exact ⟨_,hz,h.at_low k hz (fun _ hw => g hw),fun _ hw => g hw⟩

theorem rigid (h : Signal N K F G) (k : Live N K)
    (r : ∀ z ∈ K, G z = 0 → z = p) : K.Subsingleton := by
  obtain ⟨x,hx,a,l⟩ := h.lower k
  obtain ⟨y,hy,b,m⟩ := h.high k
  have e : y = x := (r _ hy b).trans (r _ hx a).symm
  have j (z : State) (hz : z ∈ K) : z = p :=
    r _ hz (h.at_high k hz (fun w hw => (m w hw).trans (e.symm ▸ l _ hz)))
  exact fun _ u _ v => (j _ u).trans (j _ v).symm

end Signal

def A := α*δ_I
def R := A/c
def delay := R*(δ_V-δ_E)
def H := 1+c/δ_E+A/δ_V
def gap (p z : State) := V z-V p-R*(E z-E p)

theorem gap_cont (p : State) : Continuous (gap p) := by unfold gap E V;fun_prop

theorem eff (hp : IsPosEquilibrium N p) (x : State) :
    rhs N x 2 = c*(I x-I p)-δ_E*(E x-E p) := by
  have a := each_eq hp 2
  simp only [rhs] at a ⊢
  linarith only [a]

theorem vir (hp : IsPosEquilibrium N p) (x : State) :
    rhs N x 3 = A*(I x-I p)-δ_V*(V x-V p) := by
  have a := each_eq hp 3
  simp only [rhs,A] at a ⊢
  linarith only [a]

theorem shift (hp : IsPosEquilibrium N p) (k : Live N K) (z : State) :
    rhs N z 0 = U z * (-(U z-U p)-(I z-I p)-(E z-E p)-(V z-V p)) := by
  have a := (point k.param hp).gain_eq (mem_singleton _) (each_eq hp 0)
  simp only [rhs]
  linarith only [congrArg (fun q => q * U z) a]

theorem gap_eq (hp : IsPosEquilibrium N p) (z : State) :
    rhs N z 3 - R*rhs N z 2 = -δ_V*gap p z - delay*(E z-E p) := by
  rw [eff hp,vir hp]
  unfold gap delay R
  norm_num [c]
  ring

theorem gap_signal (hp : IsPosEquilibrium N p) (K : Set State) :
    Signal N K (gap p) (fun z => -δ_V*gap p z - delay*(E z-E p)) := by
  refine ⟨(gap_cont p).continuousOn,?_⟩
  intro y h _
  rw [←gap_eq hp]
  exact ((sol_d h zero_lt_one 3).sub_const (V p)).sub
    (((sol_d h zero_lt_one 2).sub_const (E p)).const_mul R)

end
end AGlob.Basin.Osc.Levels

/-! Centering the log of U and eliminating the two linear filter derivatives. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State} {y : Path}

def base (z : State) := Real.log (U z) - E z/δ_E - V z/δ_V
def D (p : State) := δ_I + E p - U p*A/δ_V + I p*c/δ_E

theorem Hpos : 0 < H := by norm_num [H,A,c,δ_E,δ_I,δ_V,α]
theorem Apos : 0 < A := by norm_num [A,α,δ_I]

theorem Dpos (hp : IsPosEquilibrium N p) (k : Live N K) : 0 < D p := by
  have b := each_eq hp 1
  have f := each_eq hp 3
  simp only [rhs,γ] at b f
  have l : 0 < δ_I + E p - U p*A/δ_V := by
    apply pos_of_mul_pos_right _ (show 0 ≤ I p * δ_V from
      mul_nonneg (hp.1 1).le (by norm_num [δ_V]))
    have g : 0 < U p * N := mul_pos (hp.1 0) k.param.1
    unfold A
    norm_num [δ_V] at f ⊢
    linarith only [g,congrArg (fun q => q*U p) f,b]
  exact add_pos l (div_pos (mul_pos (hp.1 1) (by norm_num [c])) (by norm_num [δ_E]))

theorem log_U (hp : IsPosEquilibrium N p) (k : Live N K)
    (h : IsSolution N y) (hy : y 1 ∈ K) :
    HasDerivAt (fun t => Real.log (U (y t)))
      (-(U (y 1)-U p)-(I (y 1)-I p)-(E (y 1)-E p)-(V (y 1)-V p)) 1 := by
  apply ((sol_d h zero_lt_one 0).log (k.present _ hy).ne').congr_deriv
  rw [shift hp k]
  exact mul_div_cancel_left₀ _ (k.present _ hy).ne'

theorem base_signal (hp : IsPosEquilibrium N p) (k : Live N K) :
    Signal N K base (fun z => -(U z-U p)-H*(I z-I p)) := by
  have l : ContinuousOn (fun z => Real.log (U z)) K :=
    (continuous_apply 0).continuousOn.log (fun _ hz => (k.present _ hz).ne')
  have s : Continuous (fun z : State => E z/δ_E) := by unfold E; fun_prop
  have t : Continuous (fun z : State => V z/δ_V) := by unfold V; fun_prop
  refine ⟨(l.sub s.continuousOn).sub t.continuousOn,?_⟩
  intro y h hy
  apply (((log_U hp k h hy).sub ((sol_d h zero_lt_one 2).div_const δ_E)).sub
    ((sol_d h zero_lt_one 3).div_const δ_V)).congr_deriv
  rw [eff hp,vir hp]
  norm_num [H,δ_E,δ_V]
  ring

theorem inflow (hp : IsPosEquilibrium N p) (z : State) :
    rhs N z 1 = V z*(U z-U p) + U p*(V z-V p) - (δ_I+E p)*(I z-I p)
      - I p*(E z-E p) - (I z-I p)*(E z-E p) := by
  have e := each_eq hp 1
  simp only [rhs,γ] at e ⊢
  linarith only [e]

end
end AGlob.Basin.Osc.Levels

/-! The first scalar identity. Its derivative is strictly negative on one side of the U equilibrium level. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State}

def B (p z : State) := I z + U p/δ_V * V z - I p/δ_E * E z +
  (E z-E p)^2/(2*c) + (gap p z)^2/100 - D p/H * base z

def loss (e d : ℝ) := δ_E/c*e^2 + 2*d*(δ_V*d+delay*e)/100

def dB (p z : State) := (V z + D p/H)*(U z-U p) - loss (E z-E p) (gap p z)

theorem loss_bound (e d : ℝ) : (e^2+d^2)/10^5 ≤ loss e d := by
  norm_num [loss,delay,R,A,α,δ_V,δ_E,c,δ_I]
  linarith only [sq_nonneg (e+10*d),sq_nonneg e,sq_nonneg d]

theorem low_signal (hp : IsPosEquilibrium N p) (k : Live N K) :
    Signal N K (B p) (dB p) := by
  have g : Continuous (fun z : State => I z + U p/δ_V * V z - I p/δ_E * E z +
      (E z-E p)^2/(2*c) + (gap p z)^2/100) := by
    unfold gap I E V
    fun_prop
  have s := base_signal hp k
  have t := gap_signal hp K
  refine ⟨g.continuousOn.sub (continuousOn_const.mul s.cont),?_⟩
  intro y h hy
  have d := sol_d h zero_lt_one
  have f := ((((d 1).add ((d 3).const_mul (U p/δ_V))).sub
    ((d 2).const_mul (I p/δ_E))).add ((((d 2).sub_const (E p)).fun_pow 2).div_const
      (2*c))).add (((t.der h hy).fun_pow 2).div_const 100)
  apply (f.sub ((s.der h hy).const_mul (D p/H))).congr_deriv
  rw [eff hp,vir hp,inflow hp]
  unfold dB loss
  generalize y 1 = x
  norm_num [D,H,δ_E,δ_V,c,E,A,α,δ_I]
  ring

theorem on_floor (hp : IsPosEquilibrium N p) (k : Live N K)
    (b : ∀ x ∈ K, U x ≤ U p) (hz : z ∈ K) (e : dB p z = 0) : z = p := by
  have g := add_pos (show 0 < V z from k.positive hz 3) (div_pos (Dpos hp k) Hpos)
  have f := mul_nonpos_of_nonneg_of_nonpos g.le (sub_nonpos.mpr (b z hz))
  unfold dB at e
  have l := loss_bound (E z-E p) (gap p z)
  have s := sq_nonneg (E z-E p)
  have t := sq_nonneg (gap p z)
  have a : (E z-E p)^2 = 0 := by linarith only [s,t,l,e,f]
  have h : (gap p z)^2 = 0 := by linarith only [s,t,l,e,f]
  have r : E z = E p := sub_eq_zero.mp (sq_eq_zero_iff.mp a)
  have j := sq_eq_zero_iff.mp h
  have v : V z = V p := by simpa [gap,r,sub_eq_zero] using j
  have u : U z = U p := by
    apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (V z+D p/H)*(U z-U p) = 0 from ?_)).resolve_left g.ne'
    simpa [loss,j,r] using e
  have m : rhs N z 0 = 0 := stop k.toSweep hz (fun _ hw => (b _ hw).trans u.ge)
  have n := k.gain_eq hz m
  have o := (point k.param hp).gain_eq (mem_singleton _) (each_eq hp 0)
  have i : I z = I p := by linarith only [n,o,r,v,u]
  funext k
  fin_cases k
  · exact u
  · exact i
  · exact r
  · exact v

theorem exceeds (hp : IsPosEquilibrium N p) (k : Live N K) (e : ¬K.Subsingleton) :
    ∃ z ∈ K, U p < U z := by
  by_contra! h
  exact e ((low_signal hp k).rigid k (p:=p) (fun _ hz => on_floor hp k h hz))

end
end AGlob.Basin.Osc.Levels

/-! A second identity using log I and log V. Both remainders are nonnegative. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State}

def weight (p : State) := U p/A*(V p/I p)^2
def rateV (N : ℝ) (p : State) := weight p*N/(V p)^2
def L (N : ℝ) (p : State) := c/δ_E + rateV N p*A/δ_V
def penaltyI (p z : State) := U p*(V z/I z-V p/I p)^2*I z/V z
def penaltyV (N : ℝ) (p z : State) := rateV N p*(V z-V p)^2/V z

theorem Vpos (hp : IsPosEquilibrium N p) (h : 0 < N) : 0 < rateV N p := by
  have a : 0 < U p := hp.1 0
  have i : 0 < I p := hp.1 1
  have v : 0 < V p := hp.1 3
  have f := Apos
  unfold rateV weight
  positivity

theorem Lpos (hp : IsPosEquilibrium N p) (h : 0 < N) : 0 < L N p :=
  add_pos (by norm_num [c,δ_E]) (div_pos (mul_pos (Vpos hp h) Apos) (by norm_num [δ_V]))

theorem ratios_identity (hp : IsPosEquilibrium N p) (hz : InPosOrthant z) :
    rhs N z 1 / I z + weight p * (rhs N z 3 / V z) =
    V z / I z * (U z-U p) - (E z-E p) - rateV N p * (V z-V p) +
    penaltyI p z + penaltyV N p z := by
  have a : 0 < I z := hz 1
  have b : 0 < V z := hz 3
  have s : 0 < I p := hp.1 1
  have w : 0 < V p := hp.1 3
  have g : rhs N z 1 / I z + weight p * (rhs N z 3 / V z) =
      (rhs N z 1 / I z - rhs N p 1 / I p) + weight p * (rhs N z 3 / V z - rhs N p 3 / V p) := by
    simp [each_eq hp 1,each_eq hp 3]
  rw [g]
  simp only [rhs,γ,←show A = α*δ_I from rfl,penaltyI,penaltyV,rateV,weight]
  have h := Apos
  field_simp
  ring

def C (N : ℝ) (p z : State) := Real.log (I z) + weight p * Real.log (V z)
  - E z/δ_E - rateV N p/δ_V * V z - L N p/H * base z
def dC (N : ℝ) (p z : State) := (V z/I z + L N p/H)*(U z-U p) +
  penaltyI p z + penaltyV N p z

end
end AGlob.Basin.Osc.Levels

/-! The positive equilibrium level cannot be a lower bound for U on a nontrivial sweep. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State}

theorem high_signal (hp : IsPosEquilibrium N p) (k : Live N K) :
    Signal N K (C N p) (dC N p) := by
  have b := base_signal hp k
  have li : ContinuousOn (fun z => Real.log (I z)) K :=
    (continuous_apply 1).continuousOn.log (fun _ hz => (k.positive hz 1).ne')
  have lv : ContinuousOn (fun z => Real.log (V z)) K :=
    (continuous_apply 3).continuousOn.log (fun _ hz => (k.positive hz 3).ne')
  have se : Continuous (fun z : State => E z/δ_E) := by unfold E; fun_prop
  have sv : Continuous (fun z : State => rateV N p/δ_V * V z) := by unfold V; fun_prop
  refine ⟨(((li.add (continuousOn_const.mul lv)).sub se.continuousOn).sub
    sv.continuousOn).sub (continuousOn_const.mul b.cont),?_⟩
  intro y h hy
  have di : HasDerivAt (fun t => Real.log (I (y t))) (rhs N (y 1) 1 / I (y 1)) 1 :=
    (sol_d h zero_lt_one 1).log (k.positive hy 1).ne'
  have dv : HasDerivAt (fun t => Real.log (V (y t))) (rhs N (y 1) 3 / V (y 1)) 1 :=
    (sol_d h zero_lt_one 3).log (k.positive hy 3).ne'
  have g := ((di.add (dv.const_mul (weight p))).sub
    ((sol_d h zero_lt_one 2).div_const δ_E)).sub
      ((sol_d h zero_lt_one 3).const_mul (rateV N p/δ_V))
  apply (g.sub ((b.der h hy).const_mul (L N p/H))).congr_deriv
  rw [ratios_identity hp (k.positive hy),eff hp,vir hp]
  norm_num [dC,L,H,c,δ_E,δ_V,A,α,δ_I]
  ring

theorem on_ceiling (hp : IsPosEquilibrium N p) (k : Live N K)
    (b : ∀ x ∈ K, U p ≤ U x) (hz : z ∈ K) (e : dC N p z = 0) : z = p := by
  have i : 0 < I z := k.positive hz 1
  have v : 0 < V z := k.positive hz 3
  have j : 0 < I p := hp.1 1
  have w : 0 < V p := hp.1 3
  have g := add_pos (div_pos v i) (div_pos (Lpos hp k.param.1) Hpos)
  have f := mul_nonneg g.le (sub_nonneg.mpr (b z hz))
  have a : 0 < U p := hp.1 0
  have r := Vpos hp k.param.1
  have l : 0 ≤ penaltyI p z := by unfold penaltyI; positivity
  have s : 0 ≤ penaltyV N p z := by unfold penaltyV; positivity
  unfold dC at e
  have q : penaltyI p z = 0 := by linarith only [e,f,l,s]
  have t : penaltyV N p z = 0 := by linarith only [e,f,l,s]
  have u : U z = U p := sub_eq_zero.mp ((mul_eq_zero.mp (show
    (V z/I z + L N p/H)*(U z-U p) = 0 by linarith only [e,q,t])).resolve_left g.ne')
  have rv : V z = V p := by
    by_contra x
    have d := sq_pos_of_ne_zero (sub_ne_zero.mpr x)
    exact (div_pos (mul_pos r d) v).ne' t
  have ri : I z = I p := by
    have x : V z/I z = V p/I p := by
      by_contra h
      have d := sq_pos_of_ne_zero (sub_ne_zero.mpr h)
      exact (div_pos (mul_pos (mul_pos a d) i) v).ne' q
    rw [rv,div_eq_div_iff i.ne' j.ne'] at x
    exact (mul_left_cancel₀ w.ne' x).symm
  have m : rhs N z 0 = 0 := low (F:=U) (G:=fun s => rhs N s 0) k.toSweep
    (fun h => sol_d h zero_lt_one 0) hz (fun _ hw => u.le.trans (b _ hw))
  have n := k.gain_eq hz m
  have o := (point k.param hp).gain_eq (mem_singleton _) (each_eq hp 0)
  have re : E z = E p := by linarith only [n,o,ri,rv,u]
  funext k
  fin_cases k
  · exact u
  · exact ri
  · exact re
  · exact rv

theorem falls (hp : IsPosEquilibrium N p) (k : Live N K) (e : ¬K.Subsingleton) :
    ∃ z ∈ K, U z < U p := by
  by_contra! h
  exact e ((high_signal hp k).rigid k (p:=p) (fun _ hz => on_ceiling hp k h hz))

end
end AGlob.Basin.Osc.Levels

/-! An order relation for the two linear responses and a logarithmic comparison for U. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State}

theorem cap (k : Live N K) (hz : z ∈ K) : U z ≤ 1 := by
  obtain ⟨x,hx,a,m⟩ := hi k.toSweep 0
  have b := k.gain_eq hx a
  refine le_trans (m _ hz) ?_
  unfold I U E V at b
  linarith only [b,k.nonneg hx 1,k.nonneg hx 2,k.nonneg hx 3]

theorem log_gap {x y : ℝ} (l : 0 < x) (h : x ≤ y) (u : y ≤ 1) :
    Real.log x - Real.log y ≤ x-y := by
  have p := l.trans_le h
  have g := Real.log_le_sub_one_of_pos (div_pos l p)
  rw [Real.log_div l.ne' p.ne'] at g
  apply g.trans
  rw [sub_le_iff_le_add,div_le_iff₀ p]
  linarith only [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr u)]

def T := 1+δ_E/c+R*δ_E/δ_V-delay
def W (p z : State) := Real.log (U z) - Real.log (U p) + (E z-E p)/c -
   (1+1/δ_V)*gap p z
def dW (p z : State) := -(U z-U p)-T*(E z-E p)+δ_V*gap p z

theorem W_signal (hp : IsPosEquilibrium N p) (k : Live N K) :
    Signal N K (W p) (dW p) := by
  have l : ContinuousOn (fun z => Real.log (U z)) K :=
    (continuous_apply 0).continuousOn.log (fun _ hz => (k.present _ hz).ne')
  have g : Continuous (fun z : State => (E z-E p)/c) := by unfold E; fun_prop
  refine ⟨((l.sub continuousOn_const).add g.continuousOn).sub
    (continuousOn_const.mul (gap_cont p).continuousOn),?_⟩
  intro y h hy
  have v := ((log_U hp k h hy).sub_const (Real.log (U p))).add
    (((sol_d h zero_lt_one 2).sub_const (E p)).div_const c)
  apply (v.sub (((gap_signal hp K).der h hy).const_mul (1+1/δ_V))).congr_deriv
  rw [eff hp]
  norm_num [dW,T,gap,delay,R,δ_V,δ_E,c]
  ring

theorem stationary_W (a : dW p z = 0) (e : E p ≤ E z) (v : gap p z ≤ 0) :
    U z ≤ U p ∧ U z-U p+(E z-E p)/c-(1+1/δ_V)*gap p z ≤ 0 := by
  norm_num [dW,T,delay,R,A,α,δ_I,δ_V,δ_E,c] at a ⊢
  constructor <;> linarith only [a,e,v]

theorem stationary_W' (a : dW p z = 0) (e : E z ≤ E p) (v : 0 ≤ gap p z) :
    U p ≤ U z ∧ 0 ≤ U z-U p+(E z-E p)/c-(1+1/δ_V)*gap p z := by
  norm_num [dW,T,delay,R,A,α,δ_I,δ_V,δ_E,c] at a ⊢
  constructor <;> linarith only [a,e,v]

theorem signs (h : -δ_V*gap p z-delay*(E z-E p) = 0) :
    (E p ≤ E z → gap p z ≤ 0) ∧ (E z ≤ E p → 0 ≤ gap p z) ∧
    (V p ≤ V z → gap p z ≤ 0) ∧ (V z ≤ V p → 0 ≤ gap p z) := by
  norm_num [gap,delay,R,A,α,δ_I,δ_V,δ_E,c] at h ⊢
  refine ⟨?_,?_,?_,?_⟩ <;> intro k <;> linarith only [h,k]

end
end AGlob.Basin.Osc.Levels

/-! Both sides of the equilibrium in each physical coordinate, without any return estimates. -/
namespace AGlob.Basin.Osc.Levels
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {K : Set State} {p z : State}

theorem E_high (hp : IsPosEquilibrium N p) (k : Live N K) (h : ∀ x ∈ K, E p ≤ E x) :
    ∀ x ∈ K, U x ≤ U p := by
  obtain ⟨z,hz,g,b⟩ := (gap_signal hp K).high k
  have v (x : State) (hx : x ∈ K) : gap p x ≤ 0 := (b _ hx).trans ((signs g).1 (h _ hz))
  obtain ⟨y,hy,a,m⟩ := (W_signal hp k).high k
  obtain ⟨u,l⟩ := stationary_W a (h _ hy) (v _ hy)
  have f := log_gap (k.present _ hy) u (cap (point k.param hp) (mem_singleton _))
  have s : W p y ≤ 0 := by unfold W; linarith only [f,l]
  intro x hx
  have t := (m x hx).trans s
  apply (Real.log_le_log_iff (k.present _ hx) (show 0 < U p from hp.1 0)).mp
  norm_num [W,δ_V,c] at t
  linarith only [t,h _ hx,v _ hx]

theorem E_low (hp : IsPosEquilibrium N p) (k : Live N K) (h : ∀ x ∈ K, E x ≤ E p) :
    ∀ x ∈ K, U p ≤ U x := by
  obtain ⟨z,hz,g,b⟩ := (gap_signal hp K).lower k
  have v (x : State) (hx : x ∈ K) : 0 ≤ gap p x := ((signs g).2.1 (h _ hz)).trans (b _ hx)
  obtain ⟨y,hy,a,m⟩ := (W_signal hp k).lower k
  obtain ⟨u,l⟩ := stationary_W' a (h _ hy) (v _ hy)
  have f := log_gap (show 0 < U p from hp.1 0) u (cap k hy)
  have s : 0 ≤ W p y := by unfold W; linarith only [f,l]
  intro x hx
  have t := s.trans (m x hx)
  apply (Real.log_le_log_iff (show 0 < U p from hp.1 0) (k.present _ hx)).mp
  norm_num [W,δ_V,c] at t
  linarith only [t,h _ hx,v _ hx]

theorem V_high (hp : IsPosEquilibrium N p) (k : Live N K) (h : ∀ x ∈ K, V p ≤ V x) :
    ∀ x ∈ K, E p ≤ E x := by
  obtain ⟨z,hz,g,b⟩ := (gap_signal hp K).high k
  intro x hx
  have v := (b _ hx).trans ((signs g).2.2.1 (h _ hz))
  norm_num [gap,R,A,α,δ_I,c] at v
  linarith only [v,h _ hx]

theorem V_low (hp : IsPosEquilibrium N p) (k : Live N K) (h : ∀ x ∈ K, V x ≤ V p) :
    ∀ x ∈ K, E x ≤ E p := by
  obtain ⟨z,hz,g,b⟩ := (gap_signal hp K).lower k
  intro x hx
  have v := ((signs g).2.2.2 (h _ hz)).trans (b _ hx)
  norm_num [gap,R,A,α,δ_I,c] at v
  linarith only [v,h _ hx]

theorem crossing_all (hp : IsPosEquilibrium N p) (k : Live N K) (e : ¬K.Subsingleton)
    (j : Fin 4) : (∃ x ∈ K, x j < p j) ∧ (∃ y ∈ K, p j < y j) := by
  obtain ⟨x,hx,l⟩ := falls hp k e
  obtain ⟨y,hy,r⟩ := exceeds hp k e
  fin_cases j
  · exact ⟨⟨x,hx,l⟩,y,hy,r⟩
  · exact k.crossing hp e
  · constructor
    · by_contra! h
      exact r.not_ge (E_high hp k h y hy)
    · by_contra! h
      exact l.not_ge (E_low hp k h x hx)
  · constructor
    · by_contra! h
      exact r.not_ge (E_high hp k (V_high hp k h) y hy)
    · by_contra! h
      exact l.not_ge (E_low hp k (V_low hp k h) x hx)

end
end AGlob.Basin.Osc.Levels

/-! The positive equilibrium lies uniformly inside every coordinate projection of every nontrivial positive sweep. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {K : Set State} {x : Path} {p : State} {J : Set ℝ}

def Straddles (p : State) (K : Set State) (d : ℝ) :=
  ∀ j : Fin 4, (∃ z ∈ K, z j < p j - d) ∧ (∃ w ∈ K, p j + d < w j)

theorem inside_all (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) :
    ∃ d > (0:ℝ), ∀ {N p K}, N ∈ J → IsPosEquilibrium N p → Live N K →
      ¬K.Subsingleton → Straddles p K d := by
  have one (i : Fin 4) :=
    uniform_test m cJ inside (fun v => min (v.1 i-v.2.1 i) (v.2.2 i-v.1 i)) (by fun_prop) (by
      intro N p K _ hp k e
      obtain ⟨⟨x,hx,l⟩,y,hy,r⟩ := Levels.crossing_all hp k e i
      exact ⟨x,hx,y,hy,lt_min (sub_pos.mpr l) (sub_pos.mpr r)⟩)
  choose r hr g using one
  obtain ⟨i,_,mi⟩ := (isCompact_univ : IsCompact (univ : Set (Fin 4))).exists_isMinOn
    univ_nonempty (continuous_of_discreteTopology (f:=r)).continuousOn
  refine ⟨r i,hr i,?_⟩
  intro N p K a hp k e j
  obtain ⟨x,hx,y,hy,f⟩ := g j a hp k e
  have u : r i ≤ r j := mi (mem_univ j)
  obtain ⟨l,h⟩ := lt_min_iff.mp f
  exact ⟨⟨x,hx,by linarith only [u,l]⟩,y,hy,by linarith only [u,h]⟩

def Oscillates (x : Path) (p : State) (d : ℝ) :=
  ∀ j : Fin 4, Fluctuates x j (p j) d

theorem oscillation (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) :
    ∃ d > (0:ℝ), ∀ N ∈ J, ∀ p, IsPosEquilibrium N p → ∀ x : Path, IsSolution N x →
      0 < U (x 0) → x 0 ∉ StableSet N p → Oscillates x p d := by
  obtain ⟨d,hd,w⟩ := inside_all m cJ inside
  refine ⟨d,hd,?_⟩
  intro N hN p hp x hx h0 ns j
  have hn : N ∈ Ioo (0:ℝ) δ_V := ⟨(inside hN).1,(inside hN).2.trans m.2.1⟩
  have k := omega_live hn hx h0
  have e := omega_varies k hx hp (fun t => ns ((mem_stable_iff hn hx).mpr t))
  obtain ⟨⟨z,hz,g⟩,y,hy,l⟩ := w hN hp k e j
  exact fluctuate hz hy g l

theorem ae_oscillation (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) :
    ∃ d > (0:ℝ), ∀ N ∈ J, ∀ p, IsPosEquilibrium N p →
      ∀ᵐ z : State ∂volume, InNonnegOrthant z → 0 < U z →
        ∃ x : Path, IsSolution N x ∧ x 0 = z ∧ Oscillates x p d := by
  obtain ⟨d,hd,g⟩ := oscillation m cJ inside
  refine ⟨d,hd,?_⟩
  intro N hN p hp
  obtain ⟨l,u⟩ := inside hN
  have t : ∀ᵐ z : State ∂volume, z ∉ StableSet N p :=
    ae_iff.mpr (by simpa using Saddle.null m l u hp)
  filter_upwards [t] with z hz
  intro nn u0
  obtain ⟨x,e,hx,_⟩ := Entry.initial_value l (u.trans m.2.1) nn
  exact ⟨x,hx,e,g N hN p hp x hx (by rwa [e]) (by rwa [e])⟩

theorem dichotomy (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) :
    ∃ c > (0:ℝ), ∃ d > (0:ℝ), ∀ x : Path, IsSolution N x → 0 < U (x 0) →
      (Tendsto x atTop (𝓝 p) ∧ ∃ B > (0:ℝ), ∀ᶠ t : ℝ in atTop, dist (x t) p ≤ B * Real.exp (-c*t))
        ∨ (x 0 ∉ StableSet N p ∧ Oscillates x p d) := by
  obtain ⟨d,hd,g⟩ := oscillation m isCompact_singleton
    (singleton_subset_iff.mpr (show N ∈ Ioo (0:ℝ) M from ⟨l,u⟩))
  obtain ⟨c,hc,f⟩ := Saddle.Graph.exponential m l u hp
  refine ⟨c,hc,d,hd,?_⟩
  intro x hx h0
  by_cases a : x 0 ∈ StableSet N p
  · have lim := (mem_stable_iff ⟨l,u.trans m.2.1⟩ hx).mp a
    exact Or.inl ⟨lim,f _ hx lim⟩
  · exact Or.inr ⟨a,g N (mem_singleton N) _ hp _ hx h0 a⟩

end
end AGlob.Basin.Osc

/-! A complete trajectory in a common compact region and its closed range. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {K : Set State} {x : Path}

def Safe (K : Set State) (M : ℝ) :=
  IsCompact K ∧ (∀ z ∈ K, InNonnegOrthant z ∧ 0 < U z) ∧
  ∀ {N : ℝ} {x : Path}, N ∈ Ioo (0:ℝ) M → IsSolution N x → 0 < U (x 0) →
    ∀ᶠ t in atTop, x t ∈ K

theorem safe (m : IsHopfThreshold M) : ∃ K : Set State, Safe K M := by
  obtain ⟨d,h,g⟩ := Live.floor m.2.1
  let K := box 3 ∩ {z | d/2 ≤ barrier z}
  refine ⟨K,(box_compact _).inter_right (isClosed_le continuous_const barrier_cont),?_,?_⟩
  · intro z hz
    exact ⟨hz.1.1,pos_of_mul_pos_left ((half_pos h).trans_le hz.2) (Real.exp_pos _).le⟩
  intro N x n hx hu
  obtain ⟨B,hB,f⟩ := sol_box hx
  have k := omega_live ⟨n.1,n.2.trans m.2.1⟩ hx hu
  have w : IsOpen {z | size z < 3 ∧ d/2 < barrier z} :=
    (isOpen_lt size_cont continuous_const).inter (isOpen_lt continuous_const barrier_cont)
  have a := late_open hB ((eventually_ge_atTop 0).mono f) w (fun z hz =>
    ⟨(k.fits hz).2.trans_lt (by norm_num),(half_lt_self h).trans_le (g k n.2.le z hz)⟩)
  filter_upwards [a,eventually_ge_atTop (0:ℝ)] with t ht ht0
  exact ⟨⟨hx.1 _ ht0,ht.1.le⟩,ht.2.le⟩

def Entire (N : ℝ) (x : Path) := ∀ s : ℝ, IsSolution N (fun t => x (s+t))

theorem closed_range (k : Safe K M) (n : N ∈ Ioo (0:ℝ) δ_V) (e : Entire N x) (g : ∀ s, x s ∈ K) :
    Live N (closure (range x)) := by
  have sub : closure (range x) ⊆ K := closure_minimal (range_subset_iff.mpr g) k.1.isClosed
  refine ⟨⟨k.1.of_isClosed_subset isClosed_closure sub,
    (range_nonempty x).mono subset_closure,?_⟩,n,fun _ hz => (k.2.1 _ (sub hz)).2⟩
  intro z hz
  have : (comap ((↑) : range x → State) (𝓝 z)).NeBot := mem_closure_iff_comap_neBot.mp hz
  let u := Ultrafilter.of (comap ((↑) : range x → State) (𝓝 z))
  have a : Tendsto ((↑) : range x → State) u (𝓝 z) :=
    tendsto_comap.mono_left (Ultrafilter.of_le _)
  let t (i : range x) := i.property.choose
  let w (i : range x) (s : ℝ) := x (t i - 1 + s)
  have q (i : range x) : w i 1 = i := by
    unfold w
    rw [sub_add_cancel]
    exact i.property.choose_spec
  obtain ⟨p,hp,c⟩ := focus u k.1 (v:=fun i => w i 0) (fun _ => g _)
  obtain ⟨y,ey,hy,_,_⟩ := Entry.initial_value n.1 n.2 (k.2.1 _ hp).1
  rw [←ey] at c
  have f (i : range x) : IsSolution N (w i) := e (t i - 1)
  have b (s : ℝ) (hs : 0 ≤ s) : Tendsto (fun i => w i s) u (𝓝 (y s)) :=
    finite_limit (ι:=range x) (a:=fun _ => N) (w:=w) n hy tendsto_const_nhds c
      (Eventually.of_forall f) hs
  have ez := tendsto_nhds_unique (b 1 zero_le_one) (a.congr (fun i => (q i).symm))
  exact ⟨y,hy,ez,fun s hs => isClosed_closure.mem_of_tendsto (b s hs)
    (Eventually.of_forall (fun i => subset_closure (mem_range_self (t i-1+s))))⟩

end
end AGlob.Basin.Osc

/-! Recenter arbitrarily late trajectory segments. Their compact limit extends to all real times. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {K : Set State}
  {ι : Type} {a r t : ι → ℝ} {x : ι → Path} {u : Ultrafilter ι}

theorem moving (k : Safe K M) (n : N ∈ Ioo (0:ℝ) δ_V) (lim : Tendsto a u (𝓝 N))
    (grow : Tendsto r u atTop) (h : ∀ i, IsSolution (a i) (x i))
    (b : ∀ i, ∀ s ≥ -r i, 0 ≤ t i + s ∧ x i (t i + s) ∈ K) :
    ∃ y : Path, Entire N y ∧ (∀ s, y s ∈ K) ∧
      ∀ s, Tendsto (fun i => x i (t i+s)) u (𝓝 (y s)) := by
  let f (i : ι) (s : ℝ) := x i (t i+s)
  have late (s : ℝ) : ∀ᶠ i in u, 0 ≤ t i+s ∧ f i s ∈ K :=
    (grow.eventually (eventually_ge_atTop (-s))).mono (fun i hi => b i s (neg_le.mp hi))
  have g (s : ℝ) : ∃ q ∈ K, Tendsto (fun i => f i s) u (𝓝 q) := by
    obtain ⟨q,hq,v⟩ := k.1.ultrafilter_le_nhds' (u.map (fun i => f i s))
      (show ∀ᶠ i in u, f i s ∈ K from (late s).mono fun _ d => d.2)
    exact ⟨q,hq,v⟩
  choose y hy res using g
  refine ⟨y,?_,hy,res⟩
  intro s
  obtain ⟨v,e,hv,_⟩ := Entry.initial_value n.1 n.2 (k.2.1 _ (hy s)).1
  let w (i : ι) (q : ℝ) := x i (t i+s+q)
  have hw : ∀ᶠ i in u, IsSolution (a i) (w i) :=
    (late s).mono (fun i j => shift_sol (h i) j.1)
  have start : Tendsto (fun i => w i 0) u (𝓝 (v 0)) := by
    rw [e]
    simpa only [w,f,add_zero] using res s
  have eq (q : ℝ) (hq : 0 ≤ q) : v q = y (s+q) := by
    have d := finite_limit (ι:=ι) (w:=w) (a:=a) n hv lim start hw hq
    have d' : Tendsto (fun i => w i q) u (𝓝 (y (s+q))) :=
      (res (s+q)).congr (fun i => by simp only [w,f,add_assoc])
    exact tendsto_nhds_unique d d'
  refine ⟨fun q hq => by dsimp only; rw [←eq q hq]; exact hv.1 q hq,?_⟩
  intro q hq
  dsimp only
  rw [←eq q hq]
  exact (hv.2 q hq).congr (fun w hw => (eq w hw).symm) (eq q hq).symm

end
end AGlob.Basin.Osc

/-! Strict excursions of the limiting trajectory persist on the long segments. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {ι : Type} {t r : ι → ℝ} {a : ι → State} {x : ι → Path}
  {y : Path} {p : State} {d : ℝ} {u : Ultrafilter ι}

def Block (x : Path) (p : State) (d t r : ℝ) :=
  ∀ j : Fin 4, (∃ s ∈ Icc (t-r) (t+r), x s j < p j-d) ∧
    (∃ s ∈ Icc (t-r) (t+r), p j+d < x s j)

theorem from_closure (e : Straddles p (closure (range y)) d) (j : Fin 4) :
    (∃ s, y s j < p j-d) ∧ (∃ s, p j+d < y s j) := by
  obtain ⟨⟨z,hz,g⟩,w,hw,h⟩ := e j
  have a : {x : State | x j < p j-d} ∈ 𝓝 z :=
    (continuous_apply j).continuousAt.eventually (eventually_lt_nhds g)
  have b : {x : State | p j+d < x j} ∈ 𝓝 w :=
    (continuous_apply j).continuousAt.eventually (eventually_gt_nhds h)
  obtain ⟨_,l,s,rfl⟩ := mem_closure_iff_nhds.mp hz _ a
  obtain ⟨_,r,t,rfl⟩ := mem_closure_iff_nhds.mp hw _ b
  exact ⟨⟨s,l⟩,t,r⟩

theorem transfer (grow : Tendsto r u atTop) (b : Tendsto a u (𝓝 p))
    (h : ∀ s, Tendsto (fun i => x i (t i+s)) u (𝓝 (y s)))
    (e : Straddles p (closure (range y)) d) :
    ∀ᶠ i in u, Block (x i) (a i) d (t i) (r i) := by
  apply eventually_all.mpr
  intro j
  obtain ⟨⟨s,g⟩,v,f⟩ := from_closure e j
  have ht (w : ℝ) : ∀ᶠ i in u, t i+w ∈ Icc (t i-r i) (t i+r i) := by
    filter_upwards [grow.eventually (eventually_ge_atTop |w|)] with i hi
    exact ⟨add_le_add_right (abs_le.mp hi).1 _,add_le_add_right (abs_le.mp hi).2 _⟩
  have l := (tendsto_pi_nhds.mp (h s) j).eventually_lt
    ((tendsto_pi_nhds.mp b j).sub_const d) g
  have q := ((tendsto_pi_nhds.mp b j).add_const d).eventually_lt
    (tendsto_pi_nhds.mp (h v) j) f
  filter_upwards [ht s,ht v,l,q] with i hs hv hi he
  exact ⟨⟨_,hs,hi⟩,_,hv,he⟩

end
end AGlob.Basin.Osc

/-! A fixed observation window about every late deviation of prescribed size. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {K : Set State} {J : Set ℝ} {d : ℝ}

def WideEnough (J : Set ℝ) (d : ℝ) :=
  ∀ {N p K}, N ∈ J → IsPosEquilibrium N p → Live N K →
    ¬K.Subsingleton → Straddles p K d

theorem window (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) (k : Safe K M)
    (margin : WideEnough J d) {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ r > (0:ℝ), ∀ N ∈ J, ∀ p, IsPosEquilibrium N p → ∀ x : Path, IsSolution N x →
      ∀ t : ℝ, (∀ s ≥ -r, 0 ≤ t+s ∧ x (t+s) ∈ K) →
        ρ ≤ dist (x t) p → Block x p d t r := by
  by_contra! no
  let r (i : ℕ) := (i:ℝ)+1
  have bad (i : ℕ) := no (r i) (by unfold r; positivity)
  choose a ha p hp x hx t b far fail using bad
  let u := Ultrafilter.of (atTop : Filter ℕ)
  have gr : Tendsto r u atTop :=
    (tendsto_atTop_add_const_right _ 1 tendsto_natCast_atTop_atTop).mono_left (Ultrafilter.of_le _)
  obtain ⟨N,hN,l⟩ := focus u cJ (v:=a) ha
  obtain ⟨lo,hi⟩ := inside hN
  obtain ⟨q,hq,pq⟩ := point_focus m lo hi l (fun i => inside (ha i)) hp
  have n : N ∈ Ioo (0:ℝ) δ_V := ⟨lo,hi.trans m.2.1⟩
  obtain ⟨y,e,h,f⟩ := moving (t:=t) k n l gr hx b
  have live := closed_range k n e h
  have apart : ρ ≤ dist (y 0) q := by
    apply ge_of_tendsto ((f 0).dist pq)
    exact Eventually.of_forall (fun i => by simpa only [add_zero] using far i)
  have non : ¬(closure (range y)).Subsingleton := by
    intro g
    have eq := unique_eq n (live.equilibrium g (subset_closure (mem_range_self 0))) hq
    rw [eq,dist_self] at apart
    exact hρ.not_ge apart
  obtain ⟨i,hi⟩ := (transfer gr pq f (margin hN hq live non)).exists
  exact fail i hi

theorem every_deviation (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) (margin : WideEnough J d) {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ r > (0:ℝ), ∀ N ∈ J, ∀ p, IsPosEquilibrium N p → ∀ x : Path, IsSolution N x →
      0 < U (x 0) → ∀ᶠ t in atTop, ρ ≤ dist (x t) p → Block x p d t r := by
  obtain ⟨K,k⟩ := safe m
  obtain ⟨r,hr,v⟩ := window m cJ inside k margin hρ
  refine ⟨r,hr,?_⟩
  intro N hN p hp x hx u
  obtain ⟨T,ht⟩ := eventually_atTop.mp
    ((eventually_ge_atTop (0:ℝ)).and (k.2.2 (inside hN) hx u))
  filter_upwards [eventually_ge_atTop (T+r)] with t h
  exact v N hN p hp x hx t (fun s hs => ht _ (by linarith only [hs,h]))

end
end AGlob.Basin.Osc

/-! On a late part of every trajectory, the excursion times have a uniform positive duration. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N d r t : ℝ} {K : Set State} {x : Path} {p : State}

theorem speed (k : Safe K M) (m : IsHopfThreshold M) :
    ∃ B > (0:ℝ), ∀ N ∈ Ioo (0:ℝ) M, ∀ x : Path, IsSolution N x → 0 < U (x 0) →
      ∃ T ≥ (0:ℝ), ∀ s ≥ T, ∀ t ≥ T, dist (x t) (x s) ≤ B * |t-s| := by
  let D := Icc (0:ℝ) δ_V ×ˢ K
  have cD : IsCompact D := isCompact_Icc.prod k.1
  have cont : Continuous (fun z : ℝ × State => rhs z.1 z.2) :=
    continuous_snd.comp lift_smooth.continuous
  obtain ⟨L,hL⟩ := cD.bddAbove_image cont.norm.continuousOn
  refine ⟨max L 1,zero_lt_one.trans_le (le_max_right _ _),?_⟩
  intro N hN x hx h0
  obtain ⟨T,ht⟩ := eventually_atTop.mp (k.2.2 hN hx h0)
  have f : N ∈ Icc (0:ℝ) δ_V := ⟨hN.1.le,(hN.2.trans m.2.1).le⟩
  refine ⟨max T 0,le_max_right _ _,?_⟩
  intro s hs t h
  rw [dist_eq_norm,← Real.norm_eq_abs]
  exact Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f':=fun u => rhs N (x u))
    (fun u hu => (hx.2 u ((le_max_right _ _).trans hu)).mono (Ici_subset_Ici.mpr (le_max_right T 0)))
    (fun u hu => le_trans (hL ⟨(N,x u),⟨f,ht u ((le_max_left _ _).trans hu)⟩,rfl⟩) (le_max_left _ _))
    (convex_Ici (max T 0)) hs h

def Sustained (x : Path) (p : State) (d t r τ : ℝ) :=
  ∀ j : Fin 4,
    (∃ s ∈ Icc (t-r) (t+r), ∀ v ∈ Icc s (s+τ), x v j < p j-d) ∧
    (∃ s ∈ Icc (t-r) (t+r), ∀ v ∈ Icc s (s+τ), p j+d < x v j)

theorem sustain {B T : ℝ} (hb : 0 < B)
    (b : ∀ s ≥ T, ∀ v ≥ T, dist (x v) (x s) ≤ B * |v-s|) (h : T ≤ t-r)
    (w : Block x p d t r) : Sustained x p (d/2) t r (d/2/B) := by
  intro j
  have keep (s : ℝ) (hs : s ∈ Icc (t-r) (t+r)) (v : ℝ)
      (hv : v ∈ Icc s (s+d/2/B)) : |x v j - x s j| ≤ d/2 := by
    have ts := h.trans hs.1
    have f := b s ts v (ts.trans hv.1)
    rw [dist_eq_norm,abs_of_nonneg (sub_nonneg.mpr hv.1)] at f
    exact (Entry.coord_le (x v-x s) j).trans (f.trans (by
      rw [mul_comm,←le_div_iff₀ hb]
      linarith only [hv.2]))
  obtain ⟨⟨s,hs,g⟩,u,hu,f⟩ := w j
  constructor
  · exact ⟨s,hs,fun v hv => by linarith only [g,(abs_le.mp (keep s hs v hv)).2]⟩
  · exact ⟨u,hu,fun v hv => by linarith only [f,(abs_le.mp (keep u hu v hv)).1]⟩

end
end AGlob.Basin.Osc

/-! Uniform excursions of positive duration around every sufficiently late deviation from the equilibrium. -/
namespace AGlob.Basin.Osc
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N d : ℝ} {J : Set ℝ} {x : Path} {p : State}

theorem large_iff (m : IsHopfThreshold M) (inside : J ⊆ Ioo (0:ℝ) M)
    (margin : WideEnough J d) (hd : 0 < d) (hN : N ∈ J) (hp : IsPosEquilibrium N p)
    (hx : IsSolution N x) (h0 : 0 < U (x 0)) :
    x 0 ∉ StableSet N p ↔ ∃ᶠ t in atTop, d ≤ dist (x t) p := by
  have hn : N ∈ Ioo (0:ℝ) δ_V := ⟨(inside hN).1,(inside hN).2.trans m.2.1⟩
  constructor
  · intro ns
    have k := omega_live hn hx h0
    have g := omega_varies k hx hp (fun v => ns ((mem_stable_iff hn hx).mpr v))
    obtain ⟨⟨z,hz,a⟩,w,hw,b⟩ := margin hN hp k g 0
    apply (fluctuate hz hw a b).2.mono
    intro t ht
    rw [dist_eq_norm]
    have r : d ≤ x t 0 - p 0 := by linarith only [ht]
    exact (r.trans (le_abs_self _)).trans (Entry.coord_le (x t-p) 0)
  · intro freq s
    have f := (mem_stable_iff hn hx).mp s
    exact freq ((Metric.tendsto_nhds.mp f _ hd).mono (fun _ q => q.not_ge))

theorem episodes (m : IsHopfThreshold M) (cJ : IsCompact J)
    (inside : J ⊆ Ioo (0:ℝ) M) :
    ∃ d > (0:ℝ), ∃ τ > (0:ℝ), ∃ r > (0:ℝ),
    ∀ N ∈ J, ∀ p, IsPosEquilibrium N p → ∀ x : Path, IsSolution N x → 0 < U (x 0) →
      (x 0 ∉ StableSet N p ↔ ∃ᶠ t in atTop, 2*d ≤ dist (x t) p) ∧
      (∀ᶠ t in atTop, 2*d ≤ dist (x t) p → Sustained x p d t r τ) ∧
      (x 0 ∉ StableSet N p → ∃ᶠ t in atTop, Sustained x p d t r τ) := by
  obtain ⟨d,hd,g⟩ := inside_all m cJ inside
  obtain ⟨r,hr,l⟩ := every_deviation m cJ inside g hd
  obtain ⟨K,k⟩ := safe m
  obtain ⟨B,hb,b⟩ := speed k m
  refine ⟨d/2,half_pos hd,d/2/B,by positivity,r,hr,?_⟩
  intro N hN p hp x hx h0
  rw [show 2*(d/2) = d by ring]
  obtain ⟨T,_,v⟩ := b N (inside hN) x hx h0
  have h := large_iff m inside g hd hN hp hx h0
  have a : ∀ᶠ t in atTop, d ≤ dist (x t) p → Sustained x p (d/2) t r (d/2/B) := by
    filter_upwards [l N hN p hp x hx h0,eventually_ge_atTop (T+r)] with t ht hu
    exact fun e => sustain hb v (by linarith only [hu]) (ht e)
  exact ⟨h,a,fun s => ((h.mp s).and_eventually a).mono (fun _ u => u.2 u.1)⟩

end
end AGlob.Basin.Osc

#print axioms AGlob.Basin.Osc.top
#print axioms AGlob.Basin.Osc.low
#print axioms AGlob.Basin.Osc.stop
#print axioms AGlob.Basin.Osc.hi
#print axioms AGlob.Basin.Osc.lo
#print axioms AGlob.Basin.Osc.packed
#print axioms AGlob.Basin.Osc.bounded
#print axioms AGlob.Basin.Osc.Live.fits
#print axioms AGlob.Basin.Osc.Live.floor
#print axioms AGlob.Basin.Osc.Live.inner
#print axioms AGlob.Basin.Osc.Live.positive
#print axioms AGlob.Basin.Osc.pair_top
#print axioms AGlob.Basin.Osc.peak
#print axioms AGlob.Basin.Osc.pair_flat
#print axioms AGlob.Basin.Osc.strict_step
#print axioms AGlob.Basin.Osc.constant_diff
#print axioms AGlob.Basin.Osc.strict_zone
#print axioms AGlob.Basin.Osc.isolate
#print axioms AGlob.Basin.Osc.spread_deriv
#print axioms AGlob.Basin.Osc.balance
#print axioms AGlob.Basin.Osc.no_spread
#print axioms AGlob.Basin.Osc.Live.filters
#print axioms AGlob.Basin.Osc.Live.gain_eq
#print axioms AGlob.Basin.Osc.Live.if_flat_U
#print axioms AGlob.Basin.Osc.Live.if_flat_I
#print axioms AGlob.Basin.Osc.unique_eq
#print axioms AGlob.Basin.Osc.Live.frozen
#print axioms AGlob.Basin.Osc.Live.from_E
#print axioms AGlob.Basin.Osc.Live.from_V
#print axioms AGlob.Basin.Osc.Live.collapse
#print axioms AGlob.Basin.Osc.Live.equilibrium
#print axioms AGlob.Basin.Osc.Live.flat
#print axioms AGlob.Basin.Osc.each_eq
#print axioms AGlob.Basin.Osc.point
#print axioms AGlob.Basin.Osc.ratios
#print axioms AGlob.Basin.Osc.inputs
#print axioms AGlob.Basin.Osc.Live.above
#print axioms AGlob.Basin.Osc.Live.below
#print axioms AGlob.Basin.Osc.Live.upper_input
#print axioms AGlob.Basin.Osc.Live.lower_input
#print axioms AGlob.Basin.Osc.Live.crossing
#print axioms AGlob.Basin.Osc.Live.vary
#print axioms AGlob.Basin.Osc.run_index
#print axioms AGlob.Basin.Osc.many_ne
#print axioms AGlob.Basin.Osc.in_hull
#print axioms AGlob.Basin.Osc.hull_compact
#print axioms AGlob.Basin.Osc.hull_ne
#print axioms AGlob.Basin.Osc.upper
#print axioms AGlob.Basin.Osc.hits
#print axioms AGlob.Basin.Osc.focus
#print axioms AGlob.Basin.Osc.sweep_limit
#print axioms AGlob.Basin.Osc.live_limit
#print axioms AGlob.Basin.Osc.varies_limit
#print axioms AGlob.Basin.Osc.point_focus
#print axioms AGlob.Basin.Osc.uniform_test
#print axioms AGlob.Basin.Osc.omega_live
#print axioms AGlob.Basin.Osc.omega_varies
#print axioms AGlob.Basin.Osc.fluctuate
#print axioms AGlob.Basin.Osc.Levels.Signal.at_high
#print axioms AGlob.Basin.Osc.Levels.Signal.at_low
#print axioms AGlob.Basin.Osc.Levels.Signal.high
#print axioms AGlob.Basin.Osc.Levels.Signal.lower
#print axioms AGlob.Basin.Osc.Levels.Signal.rigid
#print axioms AGlob.Basin.Osc.Levels.gap_cont
#print axioms AGlob.Basin.Osc.Levels.eff
#print axioms AGlob.Basin.Osc.Levels.vir
#print axioms AGlob.Basin.Osc.Levels.shift
#print axioms AGlob.Basin.Osc.Levels.gap_eq
#print axioms AGlob.Basin.Osc.Levels.gap_signal
#print axioms AGlob.Basin.Osc.Levels.Hpos
#print axioms AGlob.Basin.Osc.Levels.Apos
#print axioms AGlob.Basin.Osc.Levels.Dpos
#print axioms AGlob.Basin.Osc.Levels.log_U
#print axioms AGlob.Basin.Osc.Levels.base_signal
#print axioms AGlob.Basin.Osc.Levels.inflow
#print axioms AGlob.Basin.Osc.Levels.loss_bound
#print axioms AGlob.Basin.Osc.Levels.low_signal
#print axioms AGlob.Basin.Osc.Levels.on_floor
#print axioms AGlob.Basin.Osc.Levels.exceeds
#print axioms AGlob.Basin.Osc.Levels.Vpos
#print axioms AGlob.Basin.Osc.Levels.Lpos
#print axioms AGlob.Basin.Osc.Levels.ratios_identity
#print axioms AGlob.Basin.Osc.Levels.high_signal
#print axioms AGlob.Basin.Osc.Levels.on_ceiling
#print axioms AGlob.Basin.Osc.Levels.falls
#print axioms AGlob.Basin.Osc.Levels.cap
#print axioms AGlob.Basin.Osc.Levels.log_gap
#print axioms AGlob.Basin.Osc.Levels.W_signal
#print axioms AGlob.Basin.Osc.Levels.stationary_W
#print axioms AGlob.Basin.Osc.Levels.stationary_W'
#print axioms AGlob.Basin.Osc.Levels.signs
#print axioms AGlob.Basin.Osc.Levels.E_high
#print axioms AGlob.Basin.Osc.Levels.E_low
#print axioms AGlob.Basin.Osc.Levels.V_high
#print axioms AGlob.Basin.Osc.Levels.V_low
#print axioms AGlob.Basin.Osc.Levels.crossing_all
#print axioms AGlob.Basin.Osc.inside_all
#print axioms AGlob.Basin.Osc.oscillation
#print axioms AGlob.Basin.Osc.ae_oscillation
#print axioms AGlob.Basin.Osc.dichotomy
#print axioms AGlob.Basin.Osc.safe
#print axioms AGlob.Basin.Osc.closed_range
#print axioms AGlob.Basin.Osc.moving
#print axioms AGlob.Basin.Osc.from_closure
#print axioms AGlob.Basin.Osc.transfer
#print axioms AGlob.Basin.Osc.window
#print axioms AGlob.Basin.Osc.every_deviation
#print axioms AGlob.Basin.Osc.speed
#print axioms AGlob.Basin.Osc.sustain
#print axioms AGlob.Basin.Osc.large_iff
#print axioms AGlob.Basin.Osc.episodes
```
