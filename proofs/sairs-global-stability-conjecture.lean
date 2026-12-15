import Statements.«sairs-global-stability-conjecture»
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Linear
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.FDeriv.Extend
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Real.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Topology.MetricSpace.ProperSpace.Real
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.MonotoneConvergence
import Mathlib.Topology.UniformSpace.Compact
import Mathlib.Topology.UniformSpace.HeineCantor

/-!
# Global asymptotic stability of the endemic SAIRS equilibrium

The mathematical starting point is CaseyRDolan's proposed argument in
https://github.com/lefttosolve-bio/left-to-solve-biology/pull/769 .
This formalization uses a different final parameter split and a direct quadratic
estimate in place of the polynomial subdivision. A logarithmic barrier supplies
persistence. Two endpoint arguments handle vanishing vital or transmission rates.
The proof uses no numerical tests or assumptions about limit sets.

The reduced coordinates are X = P S − ab, r = I'/I and z = I/I*. The equilibrium
becomes (0,0,1). Each energy is continuous and positive definite, and its derivative
is nonpositive on the entered region. Vanishing derivative forces r = 0. Compactness
and a mean value argument give successively r → 0, X → 0 and z → 1. First exit from
a sufficiently small ball gives Lyapunov stability. The result is transferred back
to the four original population fractions.

Here P = b βA + α βI and ρ = βA / P. The field uses ρ throughout. The auxiliary
number h equals 1/ρ for positive ρ. When ρ = 0 we choose h larger than a+b to
select the appropriate cases without dividing by βA. In that case the inequalities
use only ρ ≤ 1/h. The field and equilibrium still refer to the unmodified rates.
-/

/-! ## 1. Reduced coefficients and differential equations -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture

set_option maxHeartbeats 1500000

/-- Parameters of the transformed differential equation. -/
structure Coeff where
  a : ℝ
  b : ℝ
  g : ℝ
  m : ℝ
  k : ℝ
  h : ℝ
  ρ : ℝ
  L : ℝ
  ha : 0 < a
  hb : 0 < b
  hg : 0 ≤ g
  hm : 0 < m
  hgm : g ≤ m
  hbk : b < k
  hka : k ≤ a + b
  hbh : b ≤ h
  rate : ρ = 1/h ∨ (ρ = 0 ∧ a+b < h)
  hL : 0 < L

namespace Coeff
def M (p : Coeff) := max p.a p.b
def n (p : Coeff) := min p.a p.b
def σ (p : Coeff) := p.a * p.b * p.ρ
def l (p : Coeff) := p.a + p.b - p.σ
def D (p : Coeff) := p.a * p.b + p.g * p.k
def C (p : Coeff) := p.a + p.b + p.g
def J (p : Coeff) := p.g * (1 - p.k * p.ρ)
def K (p : Coeff) := p.m * p.L / p.D
def H (p : Coeff) (r : ℝ) := 1 + r * p.ρ
def T (p : Coeff) (r : ℝ) := r * (r + p.l) / p.H r
def Q (p : Coeff) (r : ℝ) := p.D + p.J * r / p.H r
def F (p : Coeff) (r : ℝ) := r^2 + p.C*r + p.D

theorem hh (p : Coeff) : 0 < p.h := p.hb.trans_le p.hbh
theorem hk (p : Coeff) : 0 < p.k := p.hb.trans p.hbk
theorem hn (p : Coeff) : 0 < p.n := lt_min p.ha p.hb
theorem hnM (p : Coeff) : p.n ≤ p.M := min_le_max
theorem hM (p : Coeff) : 0 < p.M := p.hn.trans_le p.hnM
theorem nle (p : Coeff) : p.n ≤ p.a := min_le_left _ _
theorem nlb (p : Coeff) : p.n ≤ p.b := min_le_right _ _
theorem ale (p : Coeff) : p.a ≤ p.M := le_max_left _ _
theorem ble (p : Coeff) : p.b ≤ p.M := le_max_right _ _
theorem hC (p : Coeff) : 0 < p.C := add_pos_of_pos_of_nonneg (add_pos p.ha p.hb) p.hg
theorem hD (p : Coeff) : 0 < p.D :=
  add_pos_of_pos_of_nonneg (mul_pos p.ha p.hb) (mul_nonneg p.hg p.hk.le)
theorem hK (p : Coeff) : 0 < p.K := div_pos (mul_pos p.hm p.hL) p.hD
theorem hρ (p : Coeff) : 0 ≤ p.ρ := by
  rcases p.rate with e | e
  · rw [e]; exact (one_div_pos.mpr p.hh).le
  · exact e.1.ge
theorem ρle (p : Coeff) : p.ρ ≤ 1/p.h := by
  rcases p.rate with e | e
  · exact e.le
  · rw [e.1]; exact (one_div_pos.mpr p.hh).le
theorem bρ (p : Coeff) : p.b*p.ρ ≤ 1 := by
  exact (mul_le_mul_of_nonneg_left p.ρle p.hb.le).trans (by
    rw [← mul_div_assoc,mul_one,div_le_one p.hh]; exact p.hbh)
theorem finite_rate (p : Coeff) (h : p.h ≤ p.a+p.b) : p.ρ = 1/p.h :=
  p.rate.resolve_right fun he => (not_lt.mpr h) he.2
theorem hσ (p : Coeff) : 0 ≤ p.σ := mul_nonneg (mul_pos p.ha p.hb).le p.hρ
theorem σa (p : Coeff) : p.σ ≤ p.a := by
  unfold σ
  rw [mul_assoc]
  exact mul_le_of_le_one_right p.ha.le p.bρ
theorem bl (p : Coeff) : p.b ≤ p.l := by unfold l; linarith [p.σa]
theorem hl (p : Coeff) : 0 < p.l := p.hb.trans_le p.bl
theorem hH (p : Coeff) {r : ℝ} (hr : -p.b < r) : 0 < p.H r := by
  unfold H
  rcases p.hρ.eq_or_lt with he | he
  · simp [← he]
  · nlinarith only [p.bρ,mul_lt_mul_of_pos_right hr he]
theorem hrl (p : Coeff) {r : ℝ} (hr : -p.b < r) : 0 < r + p.l := by linarith [p.bl]
theorem sum (p : Coeff) : p.M + p.n = p.a + p.b := by
  unfold M n
  rcases le_total p.a p.b with h | h
  · rw [max_eq_right h, min_eq_left h, add_comm]
  · rw [max_eq_left h, min_eq_right h]
theorem prod (p : Coeff) : p.M * p.n = p.a * p.b := by
  unfold M n
  rcases le_total p.a p.b with h | h
  · rw [max_eq_right h, min_eq_left h, mul_comm]
  · rw [max_eq_left h, min_eq_right h]
theorem σn (p : Coeff) (big : p.M < p.h) : p.σ < p.n := by
  unfold σ
  rw [← p.prod]
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_left p.ρle (mul_pos p.hM p.hn).le)
  rw [← mul_div_assoc,mul_one,div_lt_iff₀ p.hh,mul_comm p.M]
  exact mul_lt_mul_of_pos_left big p.hn
theorem Ml (p : Coeff) (big : p.M < p.h) : p.M < p.l := by
  unfold l
  linarith [p.sum, p.σn big]
theorem lH (p : Coeff) (big : p.M < p.h) : p.l < p.h := by
  rcases p.rate with hr | hr
  case inr => unfold l; linarith [hr.2,p.hσ]
  have e : (p.h - p.l) * p.h = (p.h-p.M)*(p.h-p.n) := by
    unfold l σ
    rw [hr,← p.sum, ← p.prod]
    field_simp [p.hh.ne']
    ring
  exact sub_pos.mp (pos_of_mul_pos_left (e.symm ▸ mul_pos (sub_pos.mpr big)
    (sub_pos.mpr (p.hnM.trans_lt big))) p.hh.le)
theorem gsmall (p : Coeff) (caseD : p.m * p.C < p.D) : p.g < p.M := by
  have h := (mul_le_mul_of_nonneg_right p.hgm p.hC.le).trans_lt caseD
  unfold C D at h
  have h1 := mul_le_mul_of_nonneg_left p.hka p.hg
  have h2 := mul_le_mul_of_nonneg_left p.hnM p.hM.le
  rw [p.prod] at h2
  by_contra! h0
  nlinarith [mul_self_le_mul_self p.hM.le h0]

theorem HQT (p : Coeff) {r : ℝ} (hr : -p.b < r) :
    p.H r * (p.T r + p.Q r) = p.F r := by
  unfold T Q
  field_simp [(p.hH hr).ne']
  unfold F H J C l σ D
  ring
theorem HQQ (p : Coeff) {r : ℝ} (hr : -p.b < r) :
    p.H r * (p.Q r - p.a*p.b) = p.g * (r + p.k) := by
  unfold Q
  field_simp [(p.hH hr).ne']
  unfold H J D
  ring
theorem Qab (p : Coeff) {r : ℝ} (hr : -p.b < r) : p.a*p.b ≤ p.Q r := by
  have h := mul_nonneg p.hg (show 0 ≤ r+p.k by linarith [p.hbk])
  rw [← p.HQQ hr] at h
  exact sub_nonneg.mp (nonneg_of_mul_nonneg_right h (p.hH hr))
theorem hQ (p : Coeff) {r : ℝ} (hr : -p.b < r) : 0 < p.Q r :=
  (mul_pos p.ha p.hb).trans_le (p.Qab hr)

end Coeff
end Bio.sairs_global_stability_conjecture
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

/-- Coordinates are X = P S − a b, r = I'/I and z = I/I*. -/
def dx (p : Coeff) (x r z : ℝ) :=
  p.m*(p.L-x) - p.K*z*(p.H r*x+p.D+(p.σ+p.g)*r)
def dr (p : Coeff) (x r : ℝ) := p.H r*x-r*(r+p.l)
def dz (r z : ℝ) := r*z
def W (p : Coeff) (r z : ℝ) := z*(r+p.l)
def force (p : Coeff) (r z : ℝ) := z*p.H r
def dv (p : Coeff) (x r z : ℝ) := p.force r z*x - p.l*dz r z
def df (p : Coeff) (x r z : ℝ) := dz r z + p.dv x r z * p.ρ

def good (p : Coeff) (x r z : ℝ) := -p.a*p.b < x ∧ -p.n < r ∧ 0 < z

theorem good.rb (p : Coeff) {x r z : ℝ} (h : p.good x r z) : -p.b < r := by
  linarith [p.nlb,h.2.1]

theorem good.force (p : Coeff) {x r z : ℝ} (h : p.good x r z) : 0 < p.force r z :=
  mul_pos h.2.2 (p.hH (good.rb p h))

theorem good.W (p : Coeff) {x r z : ℝ} (h : p.good x r z) : 0 < p.W r z :=
  mul_pos h.2.2 (p.hrl (good.rb p h))

theorem origin (p : Coeff) : p.good 0 0 1 :=
  ⟨by linarith [mul_pos p.ha p.hb],by linarith [p.hn],one_pos⟩

theorem KD (p : Coeff) : p.K*p.D = p.m*p.L := div_mul_cancel₀ _ p.hD.ne'

theorem dx_zero (p : Coeff) (z : ℝ) : p.dx 0 0 z = p.m*p.L*(1-z) := by
  unfold dx
  nlinarith only [p.KD,congrArg (fun y => y*z) p.KD]

theorem dr_zero (p : Coeff) (x : ℝ) : p.dr x 0 = x := by simp [dr,H]

theorem dxQ (p : Coeff) (x r z : ℝ) (hr : -p.b < r) :
    p.dx x r z = p.m*(p.L-x) - p.K*z*p.H r*(x+p.Q r) := by
  have he : p.H r*p.Q r = p.D + (p.σ+p.g)*r := by
    have e := p.HQQ hr
    unfold D H at *
    unfold σ
    linarith only [e]
  unfold dx
  nlinarith only [congrArg (fun y => p.K*z*y) he]

theorem drT (p : Coeff) (x r : ℝ) (hr : -p.b < r) :
    p.dr x r = p.H r*(x-p.T r) := by
  unfold dr T
  field_simp [(p.hH hr).ne']

theorem dr_ab (p : Coeff) (x r : ℝ) :
    p.dr x r = (x+p.a*p.b)*p.H r - (r+p.a)*(r+p.b) := by
  unfold dr H l σ; ring

theorem dv_eq (p : Coeff) (x r z : ℝ) : p.dv x r z = p.dr x r*z+r*dz r z := by
  unfold dv dr force dz; ring

theorem force_eq (p : Coeff) (r z : ℝ) : p.force r z = z + dz r z * p.ρ := by
  unfold force H dz; ring

theorem force_lb (p : Coeff) (big : p.M < p.h) {x r z : ℝ} (h : p.good x r z) :
    0 < p.df x r z + p.b*p.force r z := by
  have h1 := mul_pos (show 0 < x+p.a*p.b by linarith [h.1]) (good.force p h)
  have ha : p.a*p.ρ < 1 := by
    refine lt_of_le_of_lt (mul_le_mul_of_nonneg_left p.ρle p.ha.le) ?_
    rw [← mul_div_assoc,mul_one,div_lt_one p.hh]
    exact p.ale.trans_lt big
  have h2 := mul_pos (mul_pos h.2.2 (sub_pos.mpr ha))
    (show 0 < r+p.b by linarith [good.rb p h])
  have he : p.df x r z + p.b*p.force r z =
      p.ρ*((x+p.a*p.b)*p.force r z) + z*(1-p.a*p.ρ)*(r+p.b) := by
    unfold df dv dz force H l σ
    ring
  exact he.symm ▸ add_pos_of_nonneg_of_pos (mul_nonneg p.hρ h1.le) h2

theorem linear_part (p : Coeff) (x r z : ℝ) :
    p.dx x r z / p.K + p.dv x r z =
    -p.m*x/p.K - p.C*dz r z - p.D*(z-1) := by
  unfold dx dv force dz
  field_simp [p.hK.ne']
  have he : p.l+p.σ+p.g = p.C := by unfold l C; ring
  nlinarith only [p.KD,congrArg (fun y => p.K*z*r*y) he]

/-- Variables used by both filters. -/
def c (p : Coeff) := p.C-p.m
def d₁ (p : Coeff) := p.D-p.m*p.c
def aux (p : Coeff) (x r z : ℝ) := x/p.K+dz r z+p.c*(z-1)

theorem daux (p : Coeff) (x r z : ℝ) :
    p.dx x r z / p.K + p.dv x r z + p.c*dz r z =
    -p.m*p.aux x r z - p.d₁*(z-1) := by
  rw [p.linear_part]
  unfold aux d₁ c
  ring

def U (p : Coeff) := p.m+p.h
def ω (p : Coeff) := p.m*p.h
def B₁ (p : Coeff) := p.C*p.U-p.D-p.ω

theorem hU (p : Coeff) : 0 < p.U := add_pos p.hm p.hh
theorem hω (p : Coeff) : 0 < p.ω := mul_pos p.hm p.hh

theorem hB₁ (p : Coeff) (small : p.h ≤ p.M) : 0 < p.B₁ := by
  unfold B₁ C U D ω
  nlinarith only [mul_nonneg (sub_nonneg.mpr p.hgm)
    (show 0 ≤ p.a+p.b-p.h by linarith [p.sum,p.hn]),mul_le_mul_of_nonneg_left p.hka p.hg,
    mul_pos p.hm (show 0 < p.b by exact p.hb),
    mul_nonneg p.hg p.hm.le,mul_le_mul_of_nonneg_right p.hbh (add_pos p.ha p.hb).le,
    mul_pos p.hb p.hb]

theorem small_l (p : Coeff) (small : p.h ≤ p.M) : 0 ≤ p.l/p.h-1 := by
  rw [sub_nonneg,one_le_div p.hh]
  unfold l σ
  rw [p.finite_rate (by linarith [p.sum,p.hn]),← p.sum,← p.prod]
  rw [le_sub_comm,← mul_div_assoc,mul_one,div_le_iff₀ p.hh]
  nlinarith only [mul_nonneg (sub_nonneg.mpr small)
    (sub_nonneg.mpr (p.nlb.trans p.hbh))]

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 2. Compact sets, first exit and the common Lyapunov criterion -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

abbrev State := ℝ × ℝ × ℝ
def star : State := (0,0,1)
def lift3 (f : ℝ → ℝ → ℝ → ℝ) (s : State) := f s.1 s.2.1 s.2.2
def pack (X R Z : ℝ → ℝ) (t : ℝ) : State := (X t,R t,Z t)

theorem compact_pos {α : Type} [TopologicalSpace α] {K : Set α} (hc : IsCompact K)
    (f : α → ℝ) (hf : ContinuousOn f K) (hp : ∀ s ∈ K, 0 < f s) :
    ∃ c : ℝ, 0 < c ∧ ∀ s ∈ K, c ≤ f s := by
  by_cases hn : K.Nonempty
  · obtain ⟨s,hs,hm⟩ := hc.exists_isMinOn hn hf
    exact ⟨f s,hp s hs,fun _ h => hm h⟩
  · exact ⟨1,one_pos,fun s h => False.elim (hn ⟨s,h⟩)⟩

theorem compact_bound {α : Type} [TopologicalSpace α] {K : Set α} (hc : IsCompact K)
    (f : α → ℝ) (hf : ContinuousOn f K) :
    ∃ c : ℝ, 0 < c ∧ ∀ s ∈ K, |f s| ≤ c := by
  by_cases hn : K.Nonempty
  · obtain ⟨s,hs,hm⟩ := hc.exists_isMaxOn hn hf.abs
    exact ⟨|f s|+1,by positivity,fun y h => (hm h).trans (by simp)⟩
  · exact ⟨1,one_pos,fun s h => False.elim (hn ⟨s,h⟩)⟩

/-- On a compact set, approaching the zero set of one continuous function
    forces every continuous function vanishing there to approach zero. -/
theorem tendsto_zero_on_compact {K : Set State} (hc : IsCompact K)
    {w : ℝ → State} (hK : ∀ᶠ t in atTop, w t ∈ K)
    (f g : State → ℝ) (hf : ContinuousOn f K) (hg : Continuous g)
    (he : ∀ y ∈ K, f y = 0 → g y = 0)
    (ht : Tendsto (fun t => f (w t)) atTop (𝓝 0)) :
    Tendsto (fun t => g (w t)) atTop (𝓝 0) := by
  rw [Metric.tendsto_nhds] at ht ⊢
  intro ε hε
  have hc' : IsCompact (K ∩ {y | ε ≤ |g y|}) :=
    hc.inter_right (isClosed_le continuous_const hg.abs)
  obtain ⟨c,hc0,hc1⟩ := compact_pos hc' (fun y => |f y|)
    (hf.abs.mono inter_subset_left) (by
      intro y hy
      exact abs_pos.mpr fun h => by
        have h1 : ε ≤ |g y| := hy.2
        rw [he y hy.1 h,abs_zero] at h1
        exact (not_lt.mpr h1) hε)
  filter_upwards [hK,ht c hc0] with t hs hd
  rw [Real.dist_eq,sub_zero] at hd ⊢
  exact lt_of_not_ge (fun h => (not_lt.mpr (hc1 (w t) ⟨hs,h⟩)) hd)

/-- First hit of a level from below. -/
theorem first_level {f : ℝ → ℝ} {a b d : ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (ha : f a ≤ d) (hb : d ≤ f b) :
    ∃ t ∈ Icc a b, f t = d ∧ ∀ u ∈ Icc a t, f u ≤ d := by
  have ne : (Icc a b ∩ f ⁻¹' {d}).Nonempty := by
    obtain ⟨u,hu,he⟩ := intermediate_value_Icc hab hc (show d ∈ Icc (f a) (f b) from ⟨ha,hb⟩)
    exact ⟨u,hu,he⟩
  have hK : IsCompact (Icc a b ∩ f ⁻¹' {d}) := isCompact_Icc.of_isClosed_subset
    (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨t,⟨ht,he⟩,hle⟩ := hK.exists_isLeast ne
  change f t = d at he
  refine ⟨t,ht,he,fun u hu => ?_⟩
  by_contra! h
  have hu' := hu.2.trans ht.2
  obtain ⟨s,hs,he'⟩ := intermediate_value_Icc hu.1 (hc.mono (Icc_subset_Icc_right hu'))
    (show d ∈ Icc (f a) (f u) from ⟨ha,h.le⟩)
  have heq : s = u := le_antisymm hs.2 (hu.2.trans (hle ⟨⟨hs.1,hs.2.trans hu'⟩,he'⟩))
  exact h.ne (heq ▸ he'.symm)

/-- Last hit of a level before dropping below it. -/
theorem last_level {f : ℝ → ℝ} {a b d : ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (ha : d ≤ f a) (hb : f b ≤ d) :
    ∃ t ∈ Icc a b, f t = d ∧ ∀ u ∈ Icc t b, f u ≤ d := by
  have ne : (Icc a b ∩ f ⁻¹' {d}).Nonempty := by
    obtain ⟨u,hu,he⟩ := intermediate_value_Icc' hab hc (show d ∈ Icc (f b) (f a) from ⟨hb,ha⟩)
    exact ⟨u,hu,he⟩
  have hK : IsCompact (Icc a b ∩ f ⁻¹' {d}) := isCompact_Icc.of_isClosed_subset
    (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨t,⟨ht,he⟩,hle⟩ := hK.exists_isGreatest ne
  change f t = d at he
  refine ⟨t,ht,he,fun u hu => ?_⟩
  by_contra! h
  have hu' := ht.1.trans hu.1
  obtain ⟨s,hs,he'⟩ := intermediate_value_Icc' hu.2 (hc.mono (Icc_subset_Icc_left hu'))
    (show d ∈ Icc (f b) (f u) from ⟨hb,h.le⟩)
  have heq : s = u := le_antisymm ((hle ⟨⟨hu'.trans hs.1,hs.2⟩,he'⟩).trans hu.1) hs.1
  exact h.ne (heq ▸ he'.symm)

theorem compact_near (p : Coeff) :
    ∃ d : ℝ, 0 < d ∧ ∀ y : State, dist y star ≤ d →
      p.good y.1 y.2.1 y.2.2 ∧ p.T y.2.1 ≤ p.L := by
  have hc : ContinuousAt (fun y : State => p.T y.2.1) star := by
    unfold T
    exact ContinuousAt.div (by fun_prop) (by unfold H; fun_prop) (by simp [star,H])
  have ex : ∀ᶠ y : State in 𝓝 star, -p.a*p.b < y.1 :=
    (continuous_fst.tendsto star).eventually (lt_mem_nhds p.origin.1)
  have er : ∀ᶠ y : State in 𝓝 star, -p.n < y.2.1 :=
    ((continuous_fst.comp continuous_snd).tendsto star).eventually (lt_mem_nhds p.origin.2.1)
  have ez : ∀ᶠ y : State in 𝓝 star, 0 < y.2.2 :=
    ((continuous_snd.comp continuous_snd).tendsto star).eventually (lt_mem_nhds one_pos)
  have et : ∀ᶠ y : State in 𝓝 star, p.T y.2.1 < p.L :=
    hc.tendsto.eventually (gt_mem_nhds (by simpa [star,T] using p.hL))
  obtain ⟨d,hd,hs⟩ := Metric.nhds_basis_closedBall.mem_iff.mp
    (show {y : State | -p.a*p.b < y.1 ∧ -p.n < y.2.1 ∧ 0 < y.2.2 ∧ p.T y.2.1 < p.L}
      ∈ 𝓝 star from ex.and (er.and (ez.and et)))
  refine ⟨d,hd,fun y hy => ?_⟩
  obtain ⟨hx,hr,hz,ht⟩ := hs (show y ∈ closedBall star d from hy)
  exact ⟨⟨hx,hr,hz⟩,ht.le⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

structure Step (p : Coeff) (X R Z : ℝ → ℝ) (t : ℝ) : Prop where
  x : HasDerivAt X (p.dx (X t) (R t) (Z t)) t
  r : HasDerivAt R (p.dr (X t) (R t)) t
  z : HasDerivAt Z (dz (R t) (Z t)) t

/-- A forward solution of the reduced equations. -/
structure Flow (p : Coeff) where
  X : ℝ → ℝ
  R : ℝ → ℝ
  Z : ℝ → ℝ
  cont : ContinuousOn (pack X R Z) (Ici 0)
  step : ∀ t > 0, p.Step X R Z t

def Flow.state {p : Coeff} (w : p.Flow) := pack w.X w.R w.Z

theorem Flow.cx {p : Coeff} (w : p.Flow) : ContinuousOn w.X (Ici 0) := w.cont.fst
theorem Flow.cr {p : Coeff} (w : p.Flow) : ContinuousOn w.R (Ici 0) := w.cont.snd.fst
theorem Flow.cz {p : Coeff} (w : p.Flow) : ContinuousOn w.Z (Ici 0) := w.cont.snd.snd

/-- Input bounds from the original simplex. -/
structure Flow.Bounds {p : Coeff} (w : p.Flow) : Prop where
  rb : ∀ t ≥ 0, -p.b < w.R t
  zp : ∀ t ≥ 0, 0 < w.Z t
  xu : ∃ U : ℝ, 0 < U ∧ ∀ t ≥ 0, w.X t+p.a*p.b ≤ U
  zu : ∃ U : ℝ, ∀ t ≥ 0, w.Z t ≤ U
  xl : ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ t in atTop, ε ≤ w.X t+p.a*p.b

def Flow.Confined {p : Coeff} (w : p.Flow) : Prop :=
  ∃ K : Set State, IsCompact K ∧ (∀ s ∈ K, p.good s.1 s.2.1 s.2.2) ∧
    ∀ᶠ t in atTop, w.state t ∈ K ∧ p.T (w.R t) ≤ p.L

/-- Common contract of the Lyapunov arguments. In the compact convergence step
it suffices that zero dissipation force r = 0. -/
structure Energy (p : Coeff) where
  V : ℝ → ℝ → ℝ → ℝ
  Δ : ℝ → ℝ → ℝ → ℝ
  cv : ∀ {x r z}, p.good x r z → ContinuousAt (lift3 V) (x,r,z)
  cd : ∀ {x r z}, p.good x r z → ContinuousAt (lift3 Δ) (x,r,z)
  zero : V 0 0 1 = 0
  positive : ∀ {x r z}, p.good x r z → V x r z ≤ 0 → (x,r,z) = star
  deriv : ∀ {X R Z : ℝ → ℝ} {t : ℝ}, p.Step X R Z t → p.good (X t) (R t) (Z t) →
    HasDerivAt (fun s => V (X s) (R s) (Z s)) (Δ (X t) (R t) (Z t)) t
  strict : ∀ {x r z}, p.good x r z → p.T r ≤ p.L → 0 ≤ Δ x r z → r = 0 ∧ Δ x r z = 0

theorem Energy.nonneg {p : Coeff} (E : p.Energy) {x r z : ℝ} (h : p.good x r z) :
    0 ≤ E.V x r z := by
  by_contra! h0
  have he := congrArg (lift3 E.V) (E.positive h h0.le)
  exact h0.ne (he.trans E.zero)

theorem Energy.nonpos {p : Coeff} (E : p.Energy) {x r z : ℝ} (h : p.good x r z)
    (ht : p.T r ≤ p.L) : E.Δ x r z ≤ 0 := by
  by_contra! h0
  exact h0.ne' (E.strict h ht h0.le).2

theorem Energy.small {p : Coeff} (E : p.Energy) {ε : ℝ} (hε : 0 < ε) :
    ∃ d : ℝ, 0 < d ∧ d ≤ ε ∧
      (∀ y : State, dist y star ≤ d → p.good y.1 y.2.1 y.2.2 ∧ p.T y.2.1 ≤ p.L) ∧
      ∃ δ > 0, δ ≤ d ∧ ∀ a b : State, dist a star < δ → dist b star = d →
        lift3 E.V a < lift3 E.V b := by
  obtain ⟨r,hr,hgood⟩ := p.compact_near
  let d := min r ε
  have hd : 0 < d := lt_min hr hε
  have dr : d ≤ r := min_le_left _ _
  have hg (y : State) (hy : y ∈ sphere star d) : p.good y.1 y.2.1 y.2.2 :=
    (hgood y ((mem_sphere.mp hy).le.trans dr)).1
  obtain ⟨c,hc,hcmin⟩ := compact_pos (isCompact_sphere star d) (lift3 E.V)
    (fun y hy => (E.cv (hg y hy)).continuousWithinAt) (by
      intro y hy
      by_contra! h
      have he : y = star := E.positive (hg y hy) h
      exact hd.ne ((by rw [he,dist_self] : dist y star = 0).symm.trans (mem_sphere.mp hy)))
  have ht : ∀ᶠ y : State in 𝓝 star, lift3 E.V y < c :=
    (E.cv p.origin).tendsto.eventually (gt_mem_nhds (by
      change E.V 0 0 1 < c
      rwa [E.zero]))
  obtain ⟨s,hs,hh⟩ := Metric.mem_nhds_iff.mp
    (show {y : State | lift3 E.V y < c} ∈ 𝓝 star from ht)
  exact ⟨d,hd,min_le_right _ _,fun y hy => hgood y (hy.trans dr),min s d,lt_min hs hd,
    min_le_right _ _,fun a b ha hb => lt_of_lt_of_le (hh (mem_ball.mpr (lt_min_iff.mp ha).1))
      (hcmin b (mem_sphere.mpr hb))⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 3. Change of coordinates, equilibrium and reconstruction -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture
set_option maxHeartbeats 2000000

open Filter Topology Set
open Coeff

def Rates.P (q : Rates) := (q.δI+q.μ)*q.βA + q.α*q.βI

theorem Rates.hP (q : Rates) : 0 < q.P := by
  unfold P
  rcases q.hβA.eq_or_lt with e | e
  · rw [← e,mul_zero,zero_add]
    exact mul_pos q.hα (by linarith [q.hβ])
  · exact add_pos_of_pos_of_nonneg (mul_pos q.hb e) (mul_nonneg q.hα.le q.hβI)

/-- Identities linking the seven reduced coefficients to the eight rates. -/
structure Linked (q : Rates) (p : Coeff) : Prop where
  a : p.a = q.α+q.δA+q.μ
  b : p.b = q.δI+q.μ
  g : p.g = q.γ
  m : p.m = q.ν+q.γ+q.μ
  k : p.k = p.b+q.α
  h : p.ρ*q.P = q.βA
  L : p.m*(p.L+p.a*p.b) = q.P*(q.γ+q.μ)

theorem Rates.exists_coeff (q : Rates) (h0 : 1 < q.R0) : ∃ p : Coeff, Linked q p := by
  let a := q.α+q.δA+q.μ
  let b := q.δI+q.μ
  let m := q.ν+q.γ+q.μ
  have ha : 0 < a := by unfold a; linarith [q.hα,q.hδA,q.hμ]
  have hb : 0 < b := q.hb
  have hm : 0 < m := by unfold m; linarith [q.hν,q.hγμ]
  have hp := q.hβA
  have e : q.P = b*q.βA+q.α*q.βI := rfl
  obtain ⟨H,hbH,hH⟩ : ∃ H, b ≤ H ∧
      (q.βA/q.P = 1/H ∨ (q.βA/q.P = 0 ∧ a+b < H)) := by
    rcases hp.eq_or_lt with he | he
    · exact ⟨a+b+1,by linarith,Or.inr ⟨by rw [← he,zero_div],by linarith⟩⟩
    · refine ⟨q.P/q.βA,(le_div_iff₀ he).mpr ?_,Or.inl (by rw [one_div,inv_div])⟩
      linarith only [e,mul_nonneg q.hα.le q.hβI]
  have hl : 0 < q.P*(q.γ+q.μ)/m-a*b := by
    change 1 < (q.βA+q.α*q.βI/b)*((q.γ+q.μ)/(a*m)) at h0
    rw [sub_pos,lt_div_iff₀ hm,e]
    field_simp [ha,hb,hm] at h0
    linarith only [h0]
  have hk : b+q.α ≤ a+b := by unfold a; linarith [q.hδA,q.hμ]
  let p : Coeff := ⟨a,b,q.γ,m,b+q.α,H,q.βA/q.P,q.P*(q.γ+q.μ)/m-a*b,ha,hb,q.hγ,hm,
    by unfold m; linarith [q.hν,q.hμ], by linarith [q.hα],hk,hbH,hH,hl⟩
  exact ⟨p,rfl,rfl,rfl,rfl,rfl,div_mul_cancel₀ _ q.hP.ne',by
    change m*(q.P*(q.γ+q.μ)/m-a*b+a*b) = _
    rw [sub_add_cancel,mul_div_cancel₀ _ hm.ne']⟩

namespace Linked

def X (q : Rates) (p : Coeff) (y : Population) := q.P*y.1-p.a*p.b
def R (q : Rates) (p : Coeff) (y : Population) := q.α*y.2.1/y.2.2.1-p.b
def Z (q : Rates) (p : Coeff) (y : Population) := q.P*y.2.2.1/(q.α*p.K)

def normalize (q : Rates) (p : Coeff) (y : Population) : State :=
  (X q p y,R q p y,Z q p y)

def recover (q : Rates) (p : Coeff) (s : State) : Population :=
  let S := (s.1 + p.a*p.b)/q.P
  let A := (s.2.1+p.b)*s.2.2*p.K/q.P
  let I := q.α*s.2.2*p.K/q.P
  (S,A,I,1-S-A-I)

theorem cont_normalize (q : Rates) (p : Coeff) {y : Population} (h : interior y) :
    ContinuousAt (normalize q p) y := by
  unfold normalize X R Z
  have he := h.2.2.1.ne'
  fun_prop (disch := assumption)

theorem cont_recover (q : Rates) (p : Coeff) : Continuous (recover q p) := by
  unfold recover; fun_prop

theorem inverse (q : Rates) (p : Coeff) {y : Population} (h : interior y) :
    recover q p (normalize q p y) = y := by
  obtain ⟨s,a,i,r⟩ := y
  obtain ⟨hs,ha,hi,_,he⟩ := h
  change 0 < i at hi
  change s+a+i+r = 1 at he
  simp only [recover,normalize,X,R,Z,sub_add_cancel]
  have e1 : q.P*s/q.P = s := mul_div_cancel_left₀ s q.hP.ne'
  have e2 : q.α*a/i*(q.P*i/(q.α*p.K))*p.K/q.P = a := by
    field_simp [q.hP.ne',hi.ne',q.hα.ne',p.hK.ne']
  have e3 : q.α*(q.P*i/(q.α*p.K))*p.K/q.P = i := by
    field_simp [q.hP.ne',q.hα.ne',p.hK.ne']
  rw [e1,e2,e3,show 1-s-a-i = r by linarith]

theorem normalize_star (q : Rates) (p : Coeff) :
    normalize q p (recover q p Coeff.star) = Coeff.star := by
  simp only [normalize,recover,Coeff.star,X,R,Z,zero_add,mul_one]
  ext <;> simp only <;> field_simp [q.hP.ne',q.hα.ne',p.hK.ne'] <;> ring

theorem rb (q : Rates) (p : Coeff) {y : Population} (h : interior y) :
    -p.b < R q p y := by
  unfold R; linarith [div_pos (mul_pos q.hα h.2.1) h.2.2.1]

theorem zp (q : Rates) (p : Coeff) {y : Population} (h : interior y) :
    0 < Z q p y := div_pos (mul_pos q.hP h.2.2.1) (mul_pos q.hα p.hK)

theorem incidence {q : Rates} {p : Coeff} (c : Linked q p)
    {y : Population} (h : 0 < y.2.2.1) :
    q.βA*y.2.1+q.βI*y.2.2.1 = p.K*Z q p y*p.H (R q p y) := by
  have hi : p.b*q.βA+q.α*q.βI = q.P := by rw [c.b]; rfl
  have he : q.α*(q.βA*y.2.1+q.βI*y.2.2.1) =
      q.P*(y.2.2.1+(q.α*y.2.1-p.b*y.2.2.1)*p.ρ) := by
    nlinarith only [congrArg (fun t => y.2.2.1*t) hi,
      congrArg (fun t => (q.α*y.2.1-p.b*y.2.2.1)*t) c.h]
  unfold Z H R
  field_simp [p.hK.ne',q.hα.ne',h.ne']
  nlinarith only [he]

end Linked

end Bio.sairs_global_stability_conjecture
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Linked
set_option maxHeartbeats 2000000

open Coeff

theorem x_step {q : Rates} {p : Coeff} (c : Linked q p)
    {y : Population} (hsum : y.1+y.2.1+y.2.2.1+y.2.2.2 = 1) (hi : 0 < y.2.2.1) :
    q.P*(q.field y).1 = p.dx (X q p y) (R q p y) (Z q p y) := by
  have he : q.P*(y.2.1+y.2.2.1) = p.K*Z q p y*(R q p y+p.k) := by
    rw [c.k]
    unfold R Z; field_simp [p.hK.ne',q.hα.ne',hi.ne']; ring
  have he2 : p.H (R q p y)*(p.a*p.b)+p.g*(R q p y+p.k) =
      p.D+(p.σ+p.g)*R q p y := by
    unfold H D σ
    ring
  have he3 : q.P*(q.field y).1 = p.m*(p.L-X q p y) -
      (p.K*Z q p y*p.H (R q p y))*(X q p y + p.a*p.b) -
      p.g*(p.K*Z q p y*(R q p y+p.k)) := by
    rw [← he,← c.incidence hi]
    simp only [Rates.field,X]
    have hl := c.L
    rw [c.m,c.g]
    rw [c.m] at hl
    nlinarith only [hl,congrArg (fun t => q.P*q.γ*t) hsum]
  rw [he3]
  unfold dx
  nlinarith only [congrArg (fun t => p.K*Z q p y*t) he2]

theorem r_step {q : Rates} {p : Coeff} (c : Linked q p)
    {y : Population} (hi : 0 < y.2.2.1) :
    (q.α*(q.field y).2.1*y.2.2.1 - q.α*y.2.1*(q.field y).2.2.1)/y.2.2.1^2 =
      p.dr (X q p y) (R q p y) := by
  rw [p.dr_ab]
  simp only [Rates.field,X,sub_add_cancel,← c.a,← c.b]
  rw [c.incidence hi]
  unfold Z
  generalize p.H (R q p y) = h
  unfold R
  field_simp [hi.ne',p.hK.ne',q.hα.ne']
  ring

theorem z_step {q : Rates} {p : Coeff} (c : Linked q p)
    {y : Population} (hi : 0 < y.2.2.1) :
    q.P*(q.field y).2.2.1/(q.α*p.K) = dz (R q p y) (Z q p y) := by
  simp only [Rates.field,← c.b,R,Z,dz]
  field_simp [hi.ne',p.hK.ne',q.hα.ne']

theorem recover_star_sum (q : Rates) (p : Coeff) :
    let y := recover q p Coeff.star
    y.1+y.2.1+y.2.2.1+y.2.2.2 = 1 := by
  simp only [recover]; ring

theorem field_sum (q : Rates) {y : Population} (h : y.1+y.2.1+y.2.2.1+y.2.2.2 = 1) :
    (q.field y).1+(q.field y).2.1+(q.field y).2.2.1+(q.field y).2.2.2 = 0 := by
  simp only [Rates.field]
  linarith only [congrArg (fun t => q.μ*t) h]

theorem endemic {q : Rates} {p : Coeff} (c : Linked q p) :
    q.IsEndemic (recover q p Coeff.star) := by
  let y := recover q p Coeff.star
  have hs : 0 < y.1 := by simpa [y,recover,Coeff.star] using div_pos (mul_pos p.ha p.hb) q.hP
  have ha : 0 < y.2.1 := by simpa [y,recover,Coeff.star] using div_pos (mul_pos p.hb p.hK) q.hP
  have hi : 0 < y.2.2.1 := by simpa [y,recover,Coeff.star] using div_pos (mul_pos q.hα p.hK) q.hP
  have sum : y.1+y.2.1+y.2.2.1+y.2.2.2 = 1 := recover_star_sum q p
  have nrm : normalize q p y = Coeff.star := normalize_star q p
  have hx : X q p y = 0 := congrArg Prod.fst nrm
  have hr : R q p y = 0 := congrArg (fun s => s.2.1) nrm
  have hz : Z q p y = 1 := congrArg (fun s => s.2.2) nrm
  have f1 : (q.field y).1 = 0 := by
    have e := c.x_step sum hi
    rw [hx,hr,hz,p.dx_zero,sub_self,mul_zero] at e
    exact (mul_eq_zero.mp e).resolve_left q.hP.ne'
  have f3 : (q.field y).2.2.1 = 0 := by
    have e := c.z_step hi
    rw [hr,dz,zero_mul,div_eq_zero_iff] at e
    exact (mul_eq_zero.mp (e.resolve_right (mul_pos q.hα p.hK).ne')).resolve_left q.hP.ne'
  have f2 : (q.field y).2.1 = 0 := by
    have e := c.r_step hi
    rw [hx,hr,p.dr_zero,f3,mul_zero,sub_zero,div_eq_zero_iff] at e
    have e1 := (mul_eq_zero.mp (e.resolve_right (sq_pos_of_pos hi).ne')).resolve_right hi.ne'
    exact (mul_eq_zero.mp e1).resolve_left q.hα.ne'
  have f4 : (q.field y).2.2.2 = 0 := by linarith only [field_sum q sum,f1,f2,f3]
  have hrp : 0 < y.2.2.2 := by
    have e : 0 < q.δA*y.2.1+q.δI*y.2.2.1+q.ν*y.1 := by
      have h1 := mul_nonneg q.hδA ha.le
      have h2 := mul_nonneg q.hδI hi.le
      have h3 := mul_nonneg q.hν hs.le
      rcases q.hδA.eq_or_lt with h | h
      · rcases q.hδI.eq_or_lt with h' | h'
        · linarith [mul_pos (show 0 < q.ν by linarith [q.hR]) hs]
        · linarith [mul_pos h' hi]
      · linarith [mul_pos h ha]
    simp only [Rates.field] at f4
    exact pos_of_mul_pos_right (show 0 < (q.γ+q.μ)*y.2.2.2 by linarith only [e,f4])
      q.hγμ.le
  exact ⟨⟨hs,ha,hi,hrp,sum⟩,Prod.ext f1 (Prod.ext f2 (Prod.ext f3 f4))⟩

end Bio.sairs_global_stability_conjecture.Linked
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

def Coeff.Stable (p : Coeff) :=
  ∀ ε > 0, ∃ δ > 0, ∀ w : p.Flow, dist (w.state 0) Coeff.star < δ →
    ∀ t ≥ 0, dist (w.state t) Coeff.star < ε

def Coeff.Attracts (p : Coeff) :=
  ∀ w : p.Flow, w.Bounds → Tendsto w.state atTop (𝓝 Coeff.star)

namespace Linked
open Coeff

theorem unique_of_attracts (q : Rates) {e : Population} (h : q.GAS e)
    (y : Population) (hy : q.IsEndemic y) : y = e := by
  have hc : q.Solves (fun _ => y) := by
    refine ⟨continuousOn_const,fun _ _ => hy.1,fun t _ => ?_⟩
    rw [hy.2]
    exact ⟨hasDerivAt_const _ _, hasDerivAt_const _ _,hasDerivAt_const _ _,hasDerivAt_const _ _⟩
  exact tendsto_nhds_unique tendsto_const_nhds (h.2 _ hc)

theorem return_GAS {q : Rates} {p : Coeff} (c : Linked q p)
    (hpath : ∀ y : ℝ → Population, q.Solves y →
      ∃ w : p.Flow, w.Bounds ∧ ∀ t ≥ 0, w.state t = normalize q p (y t))
    (hs : p.Stable) (ha : p.Attracts) : q.GAS (recover q p Coeff.star) := by
  constructor
  · intro ε hε
    obtain ⟨η,hη,hrec⟩ := Metric.continuousAt_iff.mp
      ((cont_recover q p).continuousAt (x := Coeff.star)) ε hε
    obtain ⟨d,hd,hstab⟩ := hs η hη
    obtain ⟨δ,hδ,hnorm⟩ := Metric.continuousAt_iff.mp (cont_normalize q p c.endemic.1) d hd
    refine ⟨δ,hδ,fun y hy hy0 t ht => ?_⟩
    obtain ⟨w,_,hw⟩ := hpath y hy
    have e := hnorm hy0
    rw [normalize_star,← hw 0 le_rfl] at e
    have h := hrec (hstab w e t ht)
    rwa [hw t ht,inverse q p (hy.2.1 t ht)] at h
  · intro y hy
    obtain ⟨w,hb,hw⟩ := hpath y hy
    have he := ((cont_recover q p).tendsto Coeff.star).comp (ha w hb)
    apply he.congr'
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    simp only [Function.comp_apply,hw t ht,inverse q p (hy.2.1 t ht)]

theorem normalized_bounds {q : Rates} {p : Coeff} {y : ℝ → Population} (hy : q.Solves y)
    (hs : ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ (y t).1)
    (w : p.Flow) (hw : ∀ t ≥ 0, w.state t = normalize q p (y t)) : w.Bounds := by
  have ex (t : ℝ) (ht : 0 ≤ t) : w.X t = X q p (y t) := congrArg Prod.fst (hw t ht)
  have er (t : ℝ) (ht : 0 ≤ t) : w.R t = R q p (y t) := congrArg (fun s => s.2.1) (hw t ht)
  have ez (t : ℝ) (ht : 0 ≤ t) : w.Z t = Z q p (y t) := congrArg (fun s => s.2.2) (hw t ht)
  refine ⟨fun t ht => (er t ht).symm ▸ rb q p (hy.2.1 t ht),
    fun t ht => (ez t ht).symm ▸ zp q p (hy.2.1 t ht),⟨q.P,q.hP,?_⟩,
    ⟨q.P/(q.α*p.K),?_⟩,?_⟩
  · intro t ht
    obtain ⟨h1,h2,h3,h4,h5⟩ := hy.2.1 t ht
    rw [ex t ht,X,sub_add_cancel]
    exact mul_le_of_le_one_right q.hP.le (by linarith)
  · intro t ht
    obtain ⟨h1,h2,h3,h4,h5⟩ := hy.2.1 t ht
    rw [ez t ht,Z]
    exact div_le_div_of_nonneg_right (mul_le_of_le_one_right q.hP.le (by linarith))
      (mul_pos q.hα p.hK).le
  · obtain ⟨ε,he,ht⟩ := hs
    refine ⟨q.P*ε,mul_pos q.hP he,?_⟩
    filter_upwards [ht,eventually_ge_atTop (0 : ℝ)] with t h₁ h₂
    rw [ex t h₂,X,sub_add_cancel]
    exact mul_le_mul_of_nonneg_left h₁ q.hP.le

end Linked

end Bio.sairs_global_stability_conjecture
end

/-! ## 4. Differentiation and scalar comparison on the half-line -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

theorem mean {f d : ℝ → ℝ} {a b : ℝ} (hab : a < b) (hc : ContinuousOn f (Icc a b))
    (hf : ∀ t ∈ Ioo a b, HasDerivAt f (d t) t) :
    ∃ t ∈ Ioo a b, d t*(b-a) = f b-f a := by
  let k := (f b - f a)/(b-a)
  have he : k*(b-a) = f b-f a := div_mul_cancel₀ _ (sub_pos.mpr hab).ne'
  let L : ℝ →L[ℝ] ℝ := k • ContinuousLinearMap.id ℝ ℝ
  have hl (t : ℝ) : HasDerivAt (fun s => k*s) k t := by
    have hh : L 1 = k := by simp [L]
    exact (L.hasDerivAt (x := t)).congr_deriv hh
  obtain ⟨t,ht,heq⟩ := exists_hasDerivAt_eq_zero (f := fun s => f s-k*s)
    (f' := fun s => d s-k) hab (hc.sub (by fun_prop)) (by linarith only [he])
    (fun s hs => (hf s hs).sub (hl s))
  exact ⟨t,ht,by rwa [sub_eq_zero.mp heq]⟩

theorem decreasing {f d : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (hc : ContinuousOn f (Icc a b))
    (hf : ∀ t ∈ Ioo a b, HasDerivAt f (d t) t) (hn : ∀ t ∈ Ioo a b, d t ≤ 0) : f b ≤ f a := by
  rcases hab.eq_or_lt with he | h
  · rw [he]
  obtain ⟨t,ht,e⟩ := mean h hc hf
  exact sub_nonpos.mp (e ▸ mul_nonpos_of_nonpos_of_nonneg (hn t ht) (sub_nonneg.mpr hab))

theorem stay_above {f d : ℝ → ℝ} {a u : ℝ} (ha : u ≤ f a)
    (hf : ∀ t ≥ a, HasDerivAt f (d t) t ∧ (f t ≤ u → 0 ≤ d t)) :
    ∀ t ≥ a, u ≤ f t := by
  intro t ht
  by_contra! h
  have hc : ContinuousOn f (Icc a t) :=
    fun s hs => (hf s hs.1).1.continuousAt.continuousWithinAt
  obtain ⟨s,hs,hfs,hs'⟩ := last_level ht hc ha h.le
  have hst : s < t := lt_of_le_of_ne hs.2 (by intro e; subst s; linarith)
  obtain ⟨v,hv,he⟩ := mean (d := d) hst (hc.mono (Icc_subset_Icc_left hs.1))
    (fun y hy => (hf y (hs.1.trans hy.1.le)).1)
  have hv' := (hf v (hs.1.trans hv.1.le)).2 (hs' v ⟨hv.1.le,hv.2.le⟩)
  linarith only [he,hfs,h,mul_nonneg hv' (sub_nonneg.mpr hs.2)]

theorem enter_above {f d : ℝ → ℝ} {u c : ℝ} (hc : 0 < c)
    (hf : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ (f t ≤ u → c ≤ d t)) :
    ∀ᶠ t in atTop, u ≤ f t := by
  obtain ⟨a,ha⟩ := eventually_atTop.1 hf
  have ex : ∃ t ≥ a, u ≤ f t := by
    by_contra! h
    let b := a+(u-f a)/c
    have hab : a < b := lt_add_of_pos_right _ (div_pos (sub_pos.mpr (h a le_rfl)) hc)
    have hbc : c*(b-a) = u-f a := by unfold b; rw [add_sub_cancel_left,mul_div_cancel₀ _ hc.ne']
    have cont : ContinuousOn f (Icc a b) :=
      fun t ht => (ha t ht.1).1.continuousAt.continuousWithinAt
    obtain ⟨s,hs,e⟩ := mean (d := d) hab cont (fun t ht => (ha t ht.1.le).1)
    have e' := mul_le_mul_of_nonneg_right ((ha s hs.1.le).2 (h s hs.1.le).le) (sub_nonneg.mpr hab.le)
    linarith only [hbc,e,e',h b hab.le]
  obtain ⟨s,hs,hs'⟩ := ex
  exact eventually_atTop.2 ⟨s,stay_above (d := d) hs' fun t ht =>
    ⟨(ha t (hs.trans ht)).1,fun h => hc.le.trans ((ha t (hs.trans ht)).2 h)⟩⟩

theorem enter_below {f d : ℝ → ℝ} {u c : ℝ} (hc : 0 < c)
    (hf : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ (u ≤ f t → d t ≤ -c)) :
    ∀ᶠ t in atTop, f t ≤ u := by
  have e : ∀ᶠ t in atTop, -u ≤ -f t := by
    apply enter_above (f := fun t => -f t) (d := fun t => -d t) hc
    filter_upwards [hf] with t ht
    exact ⟨ht.1.neg,fun h => by linarith only [ht.2 (neg_le_neg_iff.mp h)]⟩
  simpa only [neg_le_neg_iff] using e

theorem eventually_floor {f d : ℝ → ℝ} {u : ℝ}
    (hf : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ (f t ≤ u → 0 ≤ d t)) :
    ∃ v : ℝ, ∀ᶠ t in atTop, v ≤ f t := by
  obtain ⟨a,ha⟩ := eventually_atTop.1 hf
  exact ⟨min u (f a),eventually_atTop.2 ⟨a,stay_above (d := d) (min_le_right _ _) fun t ht =>
    ⟨(ha t ht).1,fun h => (ha t ht).2 (h.trans (min_le_left _ _))⟩⟩⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

theorem squareD {f : ℝ → ℝ} {a t : ℝ} (h : HasDerivAt f a t) :
    HasDerivAt (fun s => f s ^ 2) (2*f t*a) t := by
  apply (h.pow 2).congr_deriv
  simp

theorem Step.vD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => dz (R u) (Z u)) (p.dv (X t) (R t) (Z t)) t := by
  rw [p.dv_eq]
  exact s.r.mul s.z

theorem Step.WD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.W (R u) (Z u)) (p.force (R t) (Z t)*X t) t := by
  apply (s.z.mul (s.r.add_const p.l)).congr_deriv
  unfold dr dz force
  ring

theorem Step.forceD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.force (R u) (Z u)) (p.df (X t) (R t) (Z t)) t := by
  simp only [p.force_eq]
  exact s.z.add (s.vD.mul_const p.ρ)

theorem Step.TD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (hr : -p.b < R t) :
    HasDerivAt (fun u => p.T (R u))
      ((2*R t+p.l-p.T (R t)*p.ρ)*(X t-p.T (R t))) t := by
  have hh : HasDerivAt (fun u => p.H (R u)) (p.dr (X t) (R t)*p.ρ) t :=
    (s.r.mul_const p.ρ).const_add 1
  apply ((s.r.mul (s.r.add_const p.l)).div hh (p.hH hr).ne').congr_deriv
  simp only [Pi.mul_apply]
  rw [p.drT _ _ hr]
  unfold T
  field_simp [(p.hH hr).ne']
  ring

theorem Step.QD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (hr : -p.b < R t) :
    HasDerivAt (fun u => p.Q (R u)) (p.J/(p.H (R t))^2*p.dr (X t) (R t)) t := by
  have hh : HasDerivAt (fun u => p.H (R u)) (p.dr (X t) (R t)*p.ρ) t :=
    (s.r.mul_const p.ρ).const_add 1
  apply (((s.r.const_mul p.J).div hh (p.hH hr).ne').const_add p.D).congr_deriv
  field_simp [(p.hH hr).ne']
  unfold H; ring

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Linked
set_option maxHeartbeats 2000000

open Filter Topology Set
open Coeff

theorem source_lower {f d : ℝ → ℝ} {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hf : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ a-b*f t ≤ d t) :
    ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ f t := by
  refine ⟨a/2/b,div_pos (half_pos ha) hb,?_⟩
  apply enter_above (d := d) (half_pos ha)
  filter_upwards [hf] with t ht
  refine ⟨ht.1,fun hs => ?_⟩
  rw [le_div_iff₀ hb] at hs
  linarith only [ht.2,hs]

def pool (y : Population) := y.1+y.2.2.2
def poolI (y : Population) := pool y + y.2.2.1/2

theorem pool_id (q : Rates) {y : Population} (h : interior y) :
    pool (q.field y) = (q.δA+q.μ)*y.2.1 + (q.δI+q.μ)*y.2.2.1 -
      (q.βA*y.2.1+q.βI*y.2.2.1)*y.1 := by
  simp only [pool,Rates.field]
  linarith only [congrArg (fun t => q.μ*t) h.2.2.2.2]

theorem flux_bound (q : Rates) {y : Population} (h : interior y) :
    (q.βA*y.2.1+q.βI*y.2.2.1)*y.1 ≤ (q.βA+q.βI)*y.1 := by
  obtain ⟨hs,ha,hi,hr,he⟩ := h
  exact mul_le_mul_of_nonneg_right (add_le_add
    (mul_le_of_le_one_right q.hβA (by linarith)) (mul_le_of_le_one_right q.hβI (by linarith))) hs.le

/-- Three scalar comparisons also handle the case of zero demographic turnover.
First bound S+R+I/2 from below, then S+R, then S. -/
theorem lower_S {q : Rates} {y : ℝ → Population} (hy : q.Solves y) :
    ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ (y t).1 := by
  let c := min (q.α/2) (q.δI+q.μ)
  have hc : 0 < c := lt_min (half_pos q.hα) q.hb
  have hp : ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ poolI (y t) := by
    apply source_lower (f := fun t => poolI (y t)) (d := fun t => poolI (q.field (y t)))
      hc (add_pos hc q.hβ)
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    obtain ⟨hs,_,hi,hr⟩ := hy.2.2 t ht
    have h := hy.2.1 t ht.le
    refine ⟨(hs.add hr).add (hi.div_const 2),?_⟩
    unfold poolI
    rw [pool_id q h]
    have ha := mul_le_mul_of_nonneg_right (show c ≤ q.α/2 from min_le_left _ _) h.2.1.le
    have hb := mul_le_mul_of_nonneg_right (show c ≤ q.δI+q.μ from min_le_right _ _) h.2.2.1.le
    have h1 := mul_nonneg (add_nonneg q.hδA q.hμ) h.2.1.le
    have h2 := mul_nonneg q.hβ.le (add_pos h.2.2.2.1 (half_pos h.2.2.1)).le
    simp only [pool,Rates.field]
    linarith only [ha,hb,h1,h2,flux_bound q h,congrArg (fun u => c*u) h.2.2.2.2]
  obtain ⟨ε,hε,hp'⟩ := hp
  have hr : ∃ δ > 0, ∀ᶠ t in atTop, δ ≤ pool (y t) := by
    apply source_lower (f := fun t => pool (y t)) (d := fun t => pool (q.field (y t)))
      (mul_pos (mul_pos two_pos q.hb) hε) (add_pos (mul_pos two_pos q.hb) q.hβ)
    filter_upwards [hp',eventually_gt_atTop (0 : ℝ)] with t he ht
    obtain ⟨hs,_,_,hr⟩ := hy.2.2 t ht
    have h := hy.2.1 t ht.le
    refine ⟨hs.add hr,?_⟩
    rw [pool_id q h]
    unfold poolI pool at he
    unfold pool
    linarith only [mul_le_mul_of_nonneg_left he q.hb.le,flux_bound q h,
      mul_nonneg (add_nonneg q.hδA q.hμ) h.2.1.le,mul_nonneg q.hβ.le h.2.2.2.1.le]
  obtain ⟨δ,hδ,hr'⟩ := hr
  apply source_lower (f := fun t => (y t).1) (d := fun t => (q.field (y t)).1)
    (mul_pos q.hγμ hδ) (add_pos (add_pos_of_pos_of_nonneg q.hγμ q.hν) q.hβ)
  filter_upwards [hr',eventually_gt_atTop (0 : ℝ)] with t he ht
  have h := hy.2.1 t ht.le
  refine ⟨(hy.2.2 t ht).1,?_⟩
  have hh : pool (y t) ≤ 1 := by unfold pool; linarith [h.2.2.2.2,h.2.1,h.2.2.1]
  unfold pool at he hh
  simp only [Rates.field]
  linarith only [mul_le_mul_of_nonneg_left he q.hγμ.le,mul_le_mul_of_nonneg_left hh q.hμ,
    flux_bound q h]

theorem path {q : Rates} {p : Coeff} (c : Linked q p)
    (y : ℝ → Population) (hy : q.Solves y) :
    ∃ w : p.Flow, w.Bounds ∧ ∀ t ≥ 0, w.state t = normalize q p (y t) := by
  let x := fun t => X q p (y t)
  let r := fun t => R q p (y t)
  let z := fun t => Z q p (y t)
  have hc : ContinuousOn (pack x r z) (Ici 0) := by
    intro t ht
    exact (cont_normalize q p (hy.2.1 t ht)).comp_continuousWithinAt (hy.1 t ht)
  have hd : ∀ t > 0, p.Step x r z t := by
    intro t ht
    obtain ⟨hs,ha,hi,hr⟩ := hy.2.2 t ht
    have e := hy.2.1 t ht.le
    exact ⟨((hs.const_mul q.P).sub_const (p.a*p.b)).congr_deriv
      (c.x_step e.2.2.2.2 e.2.2.1),
      (((ha.const_mul q.α).div hi e.2.2.1.ne').sub_const p.b).congr_deriv (c.r_step e.2.2.1),
      ((hi.const_mul q.P).div_const (q.α*p.K)).congr_deriv (c.z_step e.2.2.1)⟩
  let w : p.Flow := ⟨x,r,z,hc,hd⟩
  exact ⟨w,normalized_bounds hy (lower_S hy) w (fun _ _ => rfl),fun _ _ => rfl⟩

end Bio.sairs_global_stability_conjecture.Linked
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

theorem bounded_deriv_uniform {f g : ℝ → ℝ} {a M : ℝ} (hM : 0 < M)
    (h : ∀ t ≥ a, HasDerivAt f (g t) t ∧ |g t| ≤ M) : UniformContinuousOn f (Ici a) := by
  have he (s t : ℝ) (hs : a ≤ s) (hst : s ≤ t) : dist (f s) (f t) ≤ M*dist s t := by
    rcases hst.eq_or_lt with h' | h'
    · simp [h']
    obtain ⟨u,hu,eq⟩ := mean (f := f) (d := g) h'
      (fun v hv => (h v (hs.trans hv.1)).1.continuousAt.continuousWithinAt)
      (fun v hv => (h v (hs.trans hv.1.le)).1)
    rw [dist_comm,Real.dist_eq,← eq,abs_mul,Real.dist_eq,abs_sub_comm]
    exact mul_le_mul_of_nonneg_right (h u (hs.trans hu.1.le)).2 (abs_nonneg _)
  rw [Metric.uniformContinuousOn_iff]
  intro ε hε
  refine ⟨ε/M,div_pos hε hM,fun s hs t ht hd => ?_⟩
  have hh : M*dist s t < ε := by rw [mul_comm]; exact (lt_div_iff₀ hM).mp hd
  refine lt_of_le_of_lt ?_ hh
  rcases le_total s t with hst | hst
  · exact he s t hs hst
  · rw [dist_comm,dist_comm s]; exact he t s ht hst

/-- Scalar Barbalat lemma, proved by the mean value theorem on a fixed short interval. -/
theorem derivative_limit {f g : ℝ → ℝ} {a l : ℝ} (hd : ∀ t ≥ a, HasDerivAt f (g t) t)
    (hu : UniformContinuousOn g (Ici a)) (ht : Tendsto f atTop (𝓝 l)) :
    Tendsto g atTop (𝓝 0) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨δ,hδ,hu'⟩ := Metric.uniformContinuousOn_iff.mp hu (ε/2) (half_pos hε)
  let d := δ/2
  have hpos : 0 < d := half_pos hδ
  obtain ⟨T,hT⟩ := Metric.tendsto_atTop.mp ht (ε*d/4) (by positivity)
  filter_upwards [eventually_ge_atTop a,eventually_ge_atTop T] with t h₁ h₂
  have hh : t < t+d := lt_add_of_pos_right _ hpos
  obtain ⟨s,hs,e⟩ := mean (f := f) (d := g) hh
    (fun u hu => (hd u (h₁.trans hu.1)).continuousAt.continuousWithinAt)
    (fun u hu => hd u (h₁.trans hu.1.le))
  rw [add_sub_cancel_left] at e
  have hs' : dist t s < δ := by
    rw [Real.dist_eq,abs_lt]
    unfold d at hs
    constructor <;> linarith [hs.1,hs.2]
  have h1 := hu' t h₁ s (h₁.trans hs.1.le) hs'
  have h2 : dist (g s) 0 < ε/2 := by
    have h3 := dist_triangle_right (f (t+d)) (f t) l
    rw [Real.dist_eq (f (t+d)) (f t),← e,abs_mul,abs_of_pos hpos] at h3
    rw [Real.dist_eq,sub_zero]
    apply lt_of_mul_lt_mul_right _ hpos.le
    linarith only [h3,hT t h₂,hT (t+d) (h₂.trans hh.le)]
  exact lt_of_le_of_lt (dist_triangle _ (g s) _) (by linarith)

theorem tail_limit {f g : ℝ → ℝ} {a : ℝ}
    (hd : ∀ t ≥ a, HasDerivAt f (g t) t)
    (hn : ∀ t ≥ a, g t ≤ 0) (hp : ∀ t ≥ a, 0 ≤ f t) :
    ∃ c, Tendsto f atTop (𝓝 c) := by
  let h := fun t => f (max t a)
  have he : Antitone h := by
    intro s t hst
    have ha := le_max_right s a
    exact decreasing (f := f) (d := g) (max_le_max hst (le_refl a))
      (fun u hu => (hd u (ha.trans hu.1)).continuousAt.continuousWithinAt)
      (fun u hu => hd u (ha.trans hu.1.le)) (fun u hu => hn u (ha.trans hu.1.le))
  have hb : BddBelow (range h) := ⟨0,by
    rintro _ ⟨t,rfl⟩
    exact hp _ (le_max_right t a)⟩
  refine ⟨_,(tendsto_atTop_ciInf he hb).congr' ?_⟩
  filter_upwards [eventually_ge_atTop a] with t ht
  simp [h,max_eq_left ht]

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 5. Persistence and compact confinement -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set

/-- A comparison bound uniform in the negative-growth range. -/
theorem r_lower (p : Coeff) (ε : ℝ) (he : 0 < ε) {A : ℝ} (hA : 0 < A) :
    ∃ d c : ℝ, 0 < d ∧ 0 < c ∧
      ∀ x r : ℝ, ε ≤ x+p.a*p.b → -p.b < r → A ≤ p.H r → r ≤ -p.n+d → c ≤ p.dr x r := by
  let C := ε*A
  have hc : 0 < C := mul_pos he hA
  let d := min 1 (C/2/(p.M+1))
  have hm := p.hM
  have hd : 0 < d := lt_min one_pos (by positivity)
  have h1 : d ≤ 1 := min_le_left _ _
  have h2 : d*(p.M+1) ≤ C/2 := (le_div_iff₀ (by positivity : 0 < p.M+1)).mp (min_le_right _ _)
  refine ⟨d,C/2,hd,half_pos hc,fun x r hx hr hh hu => ?_⟩
  have h3 : C ≤ (x+p.a*p.b)*p.H r := by
    exact mul_le_mul hx hh hA.le (he.le.trans hx)
  have h4 : (r+p.a)*(r+p.b) ≤ d*(p.M+1) := by
    have h5 : (r+p.a)*(r+p.b) = (r+p.n)*(r+p.M) := by
      nlinarith only [p.prod,congrArg (fun y => r*y) p.sum]
    rw [h5]
    exact mul_le_mul_of_nonneg_right (show r+p.n ≤ d by linarith)
      (by linarith [p.ble] : 0 ≤ r+p.M) |>.trans
        (mul_le_mul_of_nonneg_left (by linarith [p.hn] : r+p.M ≤ p.M+1) hd.le)
  rw [p.dr_ab]; linarith

theorem r_upper (p : Coeff) (U : ℝ) (hu : 0 < U) :
    ∃ d : ℝ, 0 < d ∧ ∀ x r : ℝ, x+p.a*p.b ≤ U → d ≤ r → p.dr x r ≤ -1 := by
  let d := 1+U+U*p.ρ
  have hh := p.hρ
  have hd : 0 < d := by unfold d; positivity
  refine ⟨d,hd,fun x r hx hr => ?_⟩
  have h1 : 1 ≤ r := by unfold d at hr; linarith [mul_nonneg hu.le hh]
  have h2 : U*(p.H r) + 1 ≤ r^2 := by
    unfold H
    have h3 := mul_le_mul_of_nonneg_right hr (by linarith : 0 ≤ r)
    unfold d at h3
    nlinarith only [h1,h3,mul_le_mul_of_nonneg_left h1 hu.le]
  have h3 := mul_le_mul_of_nonneg_right hx (p.hH (by linarith [p.hb] : -p.b < r)).le
  rw [p.dr_ab]
  nlinarith only [h2,h3,mul_pos (hd.trans_le hr) p.ha,mul_pos (hd.trans_le hr) p.hb,
    mul_pos p.ha p.hb]

theorem x_upper (p : Coeff) (ε : ℝ) (he : 0 < ε) {A : ℝ} (hA : 0 < A) :
    ∃ d c : ℝ, 0 < d ∧ 0 < c ∧
      ∀ x r z : ℝ, -p.b < r → A ≤ p.H r → ε ≤ z → p.L-d ≤ x → p.dx x r z ≤ -c := by
  let C := p.K*ε*A*(p.a*p.b)
  have hc : 0 < C := mul_pos (mul_pos (mul_pos p.hK he)
    hA) (mul_pos p.ha p.hb)
  let d := min p.L (C/2/p.m)
  have hd : 0 < d := lt_min p.hL (div_pos (half_pos hc) p.hm)
  have h1 : d ≤ p.L := min_le_left _ _
  have h2 : d*p.m ≤ C/2 := (le_div_iff₀ p.hm).mp (min_le_right _ _)
  refine ⟨d,C/2,hd,half_pos hc,fun x r z hr hh hz hx => ?_⟩
  have h3 : C ≤ p.K*z*p.H r*(x+p.Q r) := by
    have hp := mul_pos p.hK (he.trans_le hz)
    exact mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hz p.hK.le) hh
      hA.le hp.le) (by linarith [p.Qab hr])
      (mul_pos p.ha p.hb).le (mul_pos hp (p.hH hr)).le
  rw [p.dxQ x r z hr]
  nlinarith only [h3,h2,mul_le_mul_of_nonneg_right hx p.hm.le]

theorem T_upper (p : Coeff) {x r d : ℝ} (hd : 0 < d)
    (hr : -p.b < r) (hx : x ≤ p.L-d) (ht : p.L ≤ p.T r) :
    (2*r+p.l-p.T r*p.ρ)*(x-p.T r) ≤ -(p.b*d) := by
  have h0 := p.hL.trans_le ht
  have hp : 0 < r := by
    have hh : 0 < r*(r+p.l) := by
      unfold T at h0
      rw [lt_div_iff₀ (p.hH hr),zero_mul] at h0
      exact h0
    exact pos_of_mul_pos_left hh (p.hrl hr).le
  have h1 : p.b ≤ 2*r+p.l-p.T r*p.ρ := by
    rw [le_sub_comm,T,div_mul_eq_mul_div,div_le_iff₀ (p.hH hr)]
    unfold H
    nlinarith only [p.bl,hp,mul_le_mul_of_nonneg_right p.bρ hp.le,
      mul_nonneg (sq_nonneg r) p.hρ]
  have hn : x-p.T r ≤ -d := by linarith
  nlinarith only [mul_le_mul_of_nonpos_right
    h1 (show x-p.T r ≤ 0 by linarith),
    mul_le_mul_of_nonneg_left hn p.hb.le]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set

def ratio (p : Coeff) (r : ℝ) := p.H r/(r+p.l)

/-- A box in (X,r) used before a lower bound for the infected population is known. -/
structure Box (p : Coeff) where
  x₀ : ℝ
  x₁ : ℝ
  r₀ : ℝ
  r₁ : ℝ
  hx : -p.a*p.b < x₀
  hr : -p.n < r₀

def Box.area {p : Coeff} (B : p.Box) : Set (ℝ × ℝ) := Icc B.x₀ B.x₁ ×ˢ Icc B.r₀ B.r₁
theorem Box.compact {p : Coeff} (B : p.Box) : IsCompact B.area := isCompact_Icc.prod isCompact_Icc
theorem Box.rb {p : Coeff} (B : p.Box) {x r : ℝ} (h : (x,r) ∈ B.area) : -p.b < r :=
  lt_of_lt_of_le (by linarith [B.hr,p.nlb] : -p.b < B.r₀) h.2.1

theorem Box.ratio_bounds {p : Coeff} (B : p.Box) :
    ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ ∀ x r : ℝ, (x,r) ∈ B.area →
      a ≤ p.ratio r ∧ p.ratio r ≤ b := by
  let f := fun y : ℝ × ℝ => p.ratio y.2
  have hc : ContinuousOn f B.area := by
    unfold f ratio H
    exact ContinuousOn.div (by fun_prop) (by fun_prop)
      fun _ h => (p.hrl (B.rb h)).ne'
  obtain ⟨a,ha,hl⟩ := compact_pos B.compact f hc
    (fun _ h => div_pos (p.hH (B.rb h)) (p.hrl (B.rb h)))
  obtain ⟨b,hb,hu⟩ := compact_bound B.compact f hc
  exact ⟨a,b,ha,hb,fun x r h => ⟨hl _ h,(le_abs_self _).trans (hu _ h)⟩⟩

theorem Box.smallW {p : Coeff} (B : p.Box) :
    ∃ δ > 0, ∀ x r z : ℝ, (x,r) ∈ B.area → 0 < z → p.W r z ≤ δ →
      p.m*(p.L/2-x) ≤ p.dx x r z := by
  let f := fun y : ℝ × ℝ => p.K*(p.H y.2*y.1+p.D+(p.σ+p.g)*y.2)/(y.2+p.l)
  have hc : ContinuousOn f B.area := by
    unfold f H
    exact ContinuousOn.div (by fun_prop) (by fun_prop)
      fun _ h => (p.hrl (B.rb h)).ne'
  obtain ⟨b,hb,hb'⟩ := compact_bound B.compact f hc
  refine ⟨p.m*p.L/2/b,div_pos (half_pos (mul_pos p.hm p.hL)) hb,fun x r z h hz hw => ?_⟩
  have hp := mul_pos hz (p.hrl (B.rb h))
  have he : p.W r z * f (x,r) = p.K*z*(p.H r*x+p.D+(p.σ+p.g)*r) := by
    simp only [W,f]
    field_simp [(p.hrl (B.rb h)).ne']
  have hh : p.W r z * f (x,r) ≤ p.m*p.L/2 :=
    (mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hb' _ h)) hp.le).trans
      ((le_div_iff₀ hb).mp hw)
  unfold dx
  linarith only [he,hh]

theorem Flow.confined_of_box {p : Coeff} (w : p.Flow) (h : w.Bounds)
    (B : p.Box) (hB : ∀ᶠ t in atTop, (w.X t,w.R t) ∈ B.area)
    (hZ : ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ w.Z t)
    (hT : ∀ᶠ t in atTop, p.T (w.R t) ≤ p.L) : w.Confined := by
  obtain ⟨ε,he,hz⟩ := hZ
  obtain ⟨U,hu⟩ := h.zu
  refine ⟨Icc B.x₀ B.x₁ ×ˢ Icc B.r₀ B.r₁ ×ˢ Icc ε U,
    isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc),fun s hs =>
      ⟨B.hx.trans_le hs.1.1,B.hr.trans_le hs.2.1.1,he.trans_le hs.2.2.1⟩,?_⟩
  filter_upwards [hB,hz,hT,eventually_ge_atTop (0 : ℝ)] with t h₁ h₂ h₃ h₄
  exact ⟨⟨h₁.1,h₁.2,h₂,hu t h₄⟩,h₃⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Set Filter Topology Real

/-- When symptomatic individuals make no new infections, W is proportional to A.
A linear correction in z removes the return flux from the log W estimate. -/
def cor (p : Coeff) := p.K*p.g*(p.k-p.b)/p.b
def boundaryV (p : Coeff) (x r z : ℝ) :=
  log (p.W r z)+(x-p.cor*z)/(p.m*p.b)
def boundaryD (p : Coeff) (x r z : ℝ) :=
  (p.m*p.L - p.W r z*(p.K*(x/p.b+p.a+p.g)+p.cor))/(p.m*p.b)

theorem cor_nonneg (p : Coeff) : 0 ≤ p.cor :=
  div_nonneg (mul_nonneg (mul_nonneg p.hK.le p.hg) (sub_nonneg.mpr p.hbk.le)) p.hb.le

theorem boundary_repr (p : Coeff) (h : p.b*p.ρ = 1) (r z : ℝ) :
    p.W r z = p.b*z*p.H r := by
  unfold W l σ H
  nlinarith only [congrArg (fun y => p.a*z*y) h,congrArg (fun y => z*r*y) h]

theorem boundary_id (p : Coeff) (he : p.b*p.ρ = 1) (x r z : ℝ) :
    p.dx x r z-p.cor*dz r z =
    p.m*(p.L-x)-p.W r z*(p.K*(x/p.b+p.a+p.g)+p.cor) := by
  have hs : p.σ = p.a := by unfold σ; rw [mul_assoc,he,mul_one]
  have hl : p.l = p.b := by unfold l; rw [hs]; ring
  have hρ : p.ρ = 1/p.b := (eq_div_iff p.hb.ne').mpr (by rw [mul_comm,he])
  unfold dx W H dz D cor
  rw [hs,hl,hρ]
  field_simp [p.hb.ne']
  ring

theorem Step.boundary {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (he : p.b*p.ρ = 1) (hr : -p.b < R t) (hz : 0 < Z t) :
    HasDerivAt (fun u => p.boundaryV (X u) (R u) (Z u))
      (p.boundaryD (X t) (R t) (Z t)) t := by
  have hw : 0 < p.W (R t) (Z t) := mul_pos hz (p.hrl hr)
  apply ((s.WD.log hw.ne').add
    ((s.x.sub (s.z.const_mul p.cor)).div_const (p.m*p.b))).congr_deriv
  have hi : p.force (R t) (Z t)*X t / p.W (R t) (Z t) = X t /p.b := by
    rw [p.boundary_repr he]
    unfold force
    field_simp [p.hb.ne',hz.ne',(p.hH hr).ne']
  unfold boundaryD
  rw [hi,p.boundary_id he]
  field_simp [p.hm.ne',p.hb.ne']
  ring

theorem Flow.H_floor {p : Coeff} (w : p.Flow) (h : w.Bounds) :
    ∃ a > 0, ∀ᶠ t in atTop, a ≤ p.H (w.R t) := by
  rcases p.bρ.lt_or_eq with hn | he
  · refine ⟨1-p.b*p.ρ,sub_pos.mpr hn,?_⟩
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    unfold H
    nlinarith only [mul_le_mul_of_nonneg_right (h.rb t ht).le p.hρ]
  obtain ⟨U,hU,hu⟩ := h.xu
  obtain ⟨V,hv⟩ := h.zu
  obtain ⟨ε,hε,hx⟩ := h.xl
  have hV : 0 < V := (h.zp 0 le_rfl).trans_le (hv 0 le_rfl)
  let C := p.K*(U/p.b+p.a+p.g)+p.cor
  have hC : 0 < C := add_pos_of_pos_of_nonneg (mul_pos p.hK
    (add_pos_of_pos_of_nonneg (add_pos (div_pos hU p.hb) p.ha) p.hg)) p.cor_nonneg
  let δ := p.m*p.L/C
  have hδ : 0 < δ := div_pos (mul_pos p.hm p.hL) hC
  let u := log δ+(-p.a*p.b-p.cor*V)/(p.m*p.b)
  let f := fun t => p.boundaryV (w.X t) (w.R t) (w.Z t)
  let d := fun t => p.boundaryD (w.X t) (w.R t) (w.Z t)
  have hmb := mul_pos p.hm p.hb
  have hd : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ (f t ≤ u → 0 ≤ d t) := by
    filter_upwards [hx,eventually_gt_atTop (0 : ℝ)] with t h₁ ht
    have hr := h.rb t ht.le
    have hz := h.zp t ht.le
    have hw : 0 < p.W (w.R t) (w.Z t) := mul_pos hz (p.hrl hr)
    refine ⟨(w.step t ht).boundary he hr hz, fun h₂ => ?_⟩
    have h₃ : p.W (w.R t) (w.Z t) ≤ δ := by
      apply (log_le_log_iff hw hδ).mp
      have hh := div_le_div_of_nonneg_right
        (sub_le_sub (show -p.a*p.b ≤ w.X t by linarith)
          (mul_le_mul_of_nonneg_left (hv t ht.le) p.cor_nonneg)) hmb.le
      unfold f boundaryV u at h₂
      linarith only [hh,h₂]
    have h₄ : p.K*(w.X t/p.b+p.a+p.g)+p.cor ≤ C := by
      have hl := div_le_div_of_nonneg_right
        (show w.X t ≤ U by linarith [hu t ht.le,mul_pos p.ha p.hb]) p.hb.le
      unfold C
      linarith only [mul_le_mul_of_nonneg_left hl p.hK.le]
    exact div_nonneg (sub_nonneg.mpr ((mul_le_mul_of_nonneg_left h₄ hw.le).trans
      ((le_div_iff₀ hC).mp h₃))) hmb.le
  obtain ⟨v,hv'⟩ := eventually_floor hd
  refine ⟨exp (v-U/(p.m*p.b))/(p.b*V),div_pos (exp_pos _) (mul_pos p.hb hV),?_⟩
  filter_upwards [hv',eventually_ge_atTop (0 : ℝ)] with t h₁ ht
  have hr := h.rb t ht
  have hz := h.zp t ht
  have hw : 0 < p.W (w.R t) (w.Z t) := mul_pos hz (p.hrl hr)
  have h₂ : v-U/(p.m*p.b) ≤ log (p.W (w.R t) (w.Z t)) := by
    have hi := div_le_div_of_nonneg_right
      (show w.X t-p.cor*w.Z t ≤ U by linarith [hu t ht,mul_nonneg p.cor_nonneg hz.le,mul_pos p.ha p.hb]) hmb.le
    unfold f boundaryV at h₁
    linarith only [h₁,hi]
  have h₃ := exp_le_exp.mpr h₂
  rw [exp_log hw,p.boundary_repr he] at h₃
  rw [div_le_iff₀ (mul_pos p.hb hV),mul_comm (p.H _)]
  exact h₃.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hv t ht) p.hb.le)
    (p.hH hr).le)

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set

theorem Flow.in_box {p : Coeff} (w : p.Flow) (h : w.Bounds) :
    ∃ B : p.Box, ∀ᶠ t in atTop, (w.X t,w.R t) ∈ B.area := by
  obtain ⟨ε,he,hx⟩ := h.xl
  obtain ⟨U,hu,hX⟩ := h.xu
  obtain ⟨A,hA,hH⟩ := w.H_floor h
  obtain ⟨d,c,hd,hc,hc'⟩ := p.r_lower ε he hA
  obtain ⟨D,hD,hD'⟩ := p.r_upper U hu
  have hr : ∀ᶠ t in atTop, -p.n+d ≤ w.R t := by
    apply enter_above (d := fun t => p.dr (w.X t) (w.R t)) hc
    filter_upwards [hx,eventually_gt_atTop (0 : ℝ),hH] with t ht ht' hh
    exact ⟨(w.step t ht').r,hc' _ _ ht (h.rb _ ht'.le) hh⟩
  have hR : ∀ᶠ t in atTop, w.R t ≤ D := by
    apply enter_below (d := fun t => p.dr (w.X t) (w.R t)) one_pos
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    exact ⟨(w.step t ht).r,hD' _ _ (hX _ ht.le)⟩
  refine ⟨⟨ε-p.a*p.b,U-p.a*p.b,-p.n+d,D,by linarith,by linarith⟩,?_⟩
  filter_upwards [hx,hr,hR,eventually_ge_atTop (0 : ℝ)] with t h₁ h₂ h₃ h₄
  exact ⟨⟨sub_le_iff_le_add.mpr h₁,le_sub_iff_add_le.mpr (hX _ h₄)⟩,h₂,h₃⟩

theorem Flow.T_le {p : Coeff} (w : p.Flow) (h : w.Bounds)
    (hZ : ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ w.Z t) :
    ∀ᶠ t in atTop, p.T (w.R t) ≤ p.L := by
  obtain ⟨ε,he,hz⟩ := hZ
  obtain ⟨A,hA,hH⟩ := w.H_floor h
  obtain ⟨d,c,hd,hc,hc'⟩ := p.x_upper ε he hA
  have hx : ∀ᶠ t in atTop, w.X t ≤ p.L-d := by
    apply enter_below (d := fun t => p.dx (w.X t) (w.R t) (w.Z t)) hc
    filter_upwards [hz,eventually_gt_atTop (0 : ℝ),hH] with t ht ht' hh
    exact ⟨(w.step t ht').x,hc' _ _ _ (h.rb _ ht'.le) hh ht⟩
  apply enter_below (f := fun t => p.T (w.R t))
    (d := fun t => (2*w.R t+p.l-p.T (w.R t)*p.ρ)*(w.X t-p.T (w.R t)))
    (mul_pos p.hb hd)
  filter_upwards [hx,eventually_gt_atTop (0 : ℝ)] with t ht ht'
  exact ⟨(w.step t ht').TD (h.rb _ ht'.le),p.T_upper hd (h.rb _ ht'.le) ht⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Real

/-- An exponential correction to log W avoids a persistence theorem. -/
theorem persist_sign {m L a b x y ρ : ℝ} (hm : 0 < m) (hl : 0 < L)
    (ha : 0 < a) (hb : 0 < b) (hlo : a ≤ ρ) (hhi : ρ ≤ b)
    (hy : m*(L/2-x) ≤ y) :
    0 ≤ ρ*x + b/m*exp (-(2*b/(L*a))*x)*y := by
  let A := 2*b/(L*a)
  have hA : 0 < A := by unfold A; positivity
  let e := exp (-A*x)
  have he : 0 < e := exp_pos _
  have h : 0 ≤ ρ*x+b*e*(L/2-x) := by
    rcases le_or_gt x 0 with hn | hp
    · have h1 : 1 ≤ e := one_le_exp_iff.mpr (mul_nonneg_of_nonpos_of_nonpos
        (neg_nonpos.mpr hA.le) hn)
      have h2 := hhi.trans (le_mul_of_one_le_right hb.le h1)
      nlinarith only [mul_le_mul_of_nonpos_right h2 hn,mul_pos (mul_pos hb he) hl]
    rcases le_or_gt x (L/2) with hn | hp'
    · exact add_nonneg (mul_pos (ha.trans_le hlo) hp).le
        (mul_nonneg (mul_pos hb he).le (sub_nonneg.mpr hn))
    have h1 : b/a ≤ A*x := by
      have h0 : A*(L/2) = b/a := by unfold A; field_simp [hl.ne',ha.ne']
      exact h0.ge.trans (mul_le_mul_of_nonneg_left hp'.le hA.le)
    have h2 : b*e ≤ a := by
      unfold e
      rw [neg_mul,exp_neg,← div_eq_mul_inv,div_le_iff₀ (exp_pos _)]
      rw [mul_comm a,← div_le_iff₀ ha]
      linarith only [h1,add_one_le_exp (A*x)]
    nlinarith only [mul_le_mul_of_nonneg_right (h2.trans hlo) hp.le,mul_pos (mul_pos hb he) hl]
  have h1 := mul_le_mul_of_nonneg_left hy (show 0 ≤ b/m*e by positivity)
  have h2 : b/m*e*(m*(L/2-x)) = b*e*(L/2-x) := by field_simp [hm.ne']
  change 0 ≤ ρ*x+b/m*e*y
  linarith only [h,h1,h2]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Real

def psi (p : Coeff) (A b x r z : ℝ) :=
  log (p.W r z)-b/(p.m*A)*exp (-A*x)

def dpsi (p : Coeff) (A b x r z : ℝ) :=
  p.ratio r*x+b/p.m*exp (-A*x)*p.dx x r z

theorem Step.psiD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    {A : ℝ} (hA : 0 < A) (b : ℝ) (hr : -p.b < R t) (hz : 0 < Z t) :
    HasDerivAt (fun u => p.psi A b (X u) (R u) (Z u)) (p.dpsi A b (X t) (R t) (Z t)) t := by
  have hw : 0 < p.W (R t) (Z t) := mul_pos hz (p.hrl hr)
  apply ((s.WD.log hw.ne').sub (((s.x.const_mul (-A)).exp).const_mul (b/(p.m*A)))).congr_deriv
  unfold dpsi W force ratio
  field_simp [p.hm.ne',hA.ne',hz.ne',(p.hrl hr).ne']
  ring

theorem Flow.persistence {p : Coeff} (w : p.Flow) (h : w.Bounds) (B : p.Box)
    (hB : ∀ᶠ t in atTop, (w.X t,w.R t) ∈ B.area) :
    ∃ ε > 0, ∀ᶠ t in atTop, ε ≤ w.Z t := by
  obtain ⟨a,b,ha,hb,hR⟩ := B.ratio_bounds
  obtain ⟨δ,hδ,hw⟩ := B.smallW
  let A := 2*b/(p.L*a)
  have hA : 0 < A := div_pos (by positivity) (mul_pos p.hL ha)
  have hC : 0 < b/(p.m*A) := div_pos hb (mul_pos p.hm hA)
  let u := log δ-b/(p.m*A)*exp (-A*B.x₀)
  let f := fun t => p.psi A b (w.X t) (w.R t) (w.Z t)
  let d := fun t => p.dpsi A b (w.X t) (w.R t) (w.Z t)
  have hd : ∀ᶠ t in atTop, HasDerivAt f (d t) t ∧ (f t ≤ u → 0 ≤ d t) := by
    filter_upwards [hB,eventually_gt_atTop (0 : ℝ)] with t h₁ ht
    have hr := h.rb _ ht.le
    have hz := h.zp _ ht.le
    refine ⟨(w.step t ht).psiD hA b hr hz, fun he => ?_⟩
    obtain ⟨hl,hu⟩ := hR _ _ h₁
    apply persist_sign p.hm p.hL ha hb hl hu
    apply hw _ _ _ h₁ hz
    have hp : 0 < p.W (w.R t) (w.Z t) := mul_pos hz (p.hrl hr)
    apply (log_le_log_iff hp hδ).mp
    have h2 := mul_le_mul_of_nonneg_left (exp_le_exp.mpr
      (mul_le_mul_of_nonpos_left h₁.1.1 (neg_nonpos.mpr hA.le))) hC.le
    unfold f psi u at he
    linarith only [he,h2]
  obtain ⟨v,hv⟩ := eventually_floor hd
  have hrL : 0 < B.r₁+p.l := by
    obtain ⟨t,ht⟩ := hB.exists
    linarith [(p.hrl (B.rb ht)),ht.2.2]
  refine ⟨exp v/(B.r₁+p.l),div_pos (exp_pos _) hrL,?_⟩
  filter_upwards [hv,hB,eventually_ge_atTop (0 : ℝ)] with t he ht ht'
  have hz := h.zp t ht'
  have hp : 0 < p.W (w.R t) (w.Z t) := mul_pos hz (p.hrl (B.rb ht))
  have h1 : v ≤ log (p.W (w.R t) (w.Z t)) :=
    le_trans he (sub_le_self _ (mul_pos hC (exp_pos _)).le)
  have h2 := exp_le_exp.mpr h1
  rw [exp_log hp] at h2
  exact (div_le_iff₀ hrL).mpr (h2.trans (mul_le_mul_of_nonneg_left
    (add_le_add_left ht.2.2 p.l) hz.le))

theorem Flow.confined {p : Coeff} (w : p.Flow) (h : w.Bounds) : w.Confined := by
  obtain ⟨B,hB⟩ := w.in_box h
  have hz := w.persistence h B hB
  exact w.confined_of_box h B hB hz (w.T_le h hz)

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 6. Lyapunov stability and global attraction -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

theorem Energy.stability {p : Coeff} (E : p.Energy) : p.Stable := by
  intro ε hε
  obtain ⟨d,hd,hdε,hg,δ,hδ,hδd,hs⟩ := E.small hε
  refine ⟨δ,hδ,fun w h0 t ht => ?_⟩
  let f := fun u => dist (w.state u) star
  have hc : ContinuousOn f (Icc 0 t) :=
    (show Continuous (fun s : State => dist s star) by fun_prop).comp_continuousOn
      ((show ContinuousOn w.state (Ici 0) from w.cont).mono Icc_subset_Ici_self)
  by_contra! h
  obtain ⟨s,hst,he,hs'⟩ := first_level (f := f) ht hc (h0.le.trans hδd) (hdε.trans h)
  have hg' (u : ℝ) (hu : u ∈ Icc 0 s) :
      p.good (w.X u) (w.R u) (w.Z u) ∧ p.T (w.R u) ≤ p.L :=
    hg (w.state u) (hs' u hu)
  let v := fun u => E.V (w.X u) (w.R u) (w.Z u)
  let g := fun u => E.Δ (w.X u) (w.R u) (w.Z u)
  have hv : ContinuousOn v (Icc 0 s) := by
    intro u hu
    have hh : ContinuousAt (lift3 E.V) (w.state u) := E.cv (hg' u hu).1
    exact hh.comp_continuousWithinAt ((w.cont.mono Icc_subset_Ici_self) u hu)
  have hn := decreasing (d := g) hst.1 hv (fun u hu => E.deriv (w.step u hu.1)
    (hg' u (Ioo_subset_Icc_self hu)).1) (fun u hu => E.nonpos
      (hg' u (Ioo_subset_Icc_self hu)).1 (hg' u (Ioo_subset_Icc_self hu)).2)
  exact (not_lt.mpr hn) (hs (w.state 0) (w.state s) h0 he)

theorem uniform_pair {A B : Type} [PseudoMetricSpace A] [PseudoMetricSpace B]
    {f : ℝ → A} {g : ℝ → B} {s : Set ℝ}
    (hf : UniformContinuousOn f s) (hg : UniformContinuousOn g s) :
    UniformContinuousOn (fun t => (f t,g t)) s := by
  rw [Metric.uniformContinuousOn_iff] at hf hg ⊢
  intro ε hε
  obtain ⟨a,ha,ha'⟩ := hf ε hε
  obtain ⟨b,hb,hb'⟩ := hg ε hε
  refine ⟨min a b,lt_min ha hb,fun x hx y hy h => ?_⟩
  rw [Prod.dist_eq]
  exact max_lt (ha' x hx y hy (lt_min_iff.mp h).1) (hb' x hx y hy (lt_min_iff.mp h).2)

theorem Flow.uniform {p : Coeff} (w : p.Flow) {K : Set State}
    (hc : IsCompact K) {a : ℝ} (ha : 0 < a) (hk : ∀ t ≥ a, w.state t ∈ K) :
    UniformContinuousOn w.state (Ici a) := by
  have u (f : ℝ → ℝ) (g : State → ℝ) (hg : Continuous g)
      (hd : ∀ t > 0, HasDerivAt f (g (w.state t)) t) : UniformContinuousOn f (Ici a) := by
    obtain ⟨M,hM,hM'⟩ := compact_bound hc g hg.continuousOn
    exact bounded_deriv_uniform (g := fun t => g (w.state t)) hM fun t ht =>
      ⟨hd t (ha.trans_le ht),hM' _ (hk t ht)⟩
  exact uniform_pair (u w.X (lift3 p.dx) (by unfold lift3 dx H; fun_prop)
      fun t ht => (w.step t ht).x)
    (uniform_pair (u w.R (fun s => p.dr s.1 s.2.1) (by unfold dr H; fun_prop)
      fun t ht => (w.step t ht).r)
      (u w.Z (fun s => dz s.2.1 s.2.2) (by unfold dz; fun_prop)
        fun t ht => (w.step t ht).z))

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Filter Topology Set Metric

theorem Energy.converge {p : Coeff} (E : p.Energy) (w : p.Flow) (h : w.Confined) :
    Tendsto w.state atTop (𝓝 star) := by
  obtain ⟨K,hK,hg,hk⟩ := h
  obtain ⟨a,ha⟩ := eventually_atTop.1 (hk.and (eventually_gt_atTop (0 : ℝ)))
  have ha0 := (ha a le_rfl).2
  have hw (t : ℝ) (ht : a ≤ t) := (ha t ht).1.1
  have hw' : ∀ᶠ t in atTop, w.state t ∈ K := hk.mono fun _ h => h.1
  have goodt (t : ℝ) (ht : a ≤ t) : p.good (w.X t) (w.R t) (w.Z t) :=
    hg (w.state t) (hw t ht)
  have st (t : ℝ) (ht : a ≤ t) := w.step t (ha0.trans_le ht)
  have bar (f : ℝ → ℝ) (g : State → ℝ) (hc : ContinuousOn g K)
      (hd : ∀ t ≥ a, HasDerivAt f (g (w.state t)) t) {l : ℝ} (ht : Tendsto f atTop (𝓝 l)) :
      Tendsto (fun t => g (w.state t)) atTop (𝓝 0) :=
    derivative_limit hd ((hK.uniformContinuousOn_of_continuous hc).comp (w.uniform hK ha0 hw)
      (fun t ht => hw t ht)) ht
  let V := fun t => E.V (w.X t) (w.R t) (w.Z t)
  let D := lift3 E.Δ
  have dc : ContinuousOn D K := fun s hs => (E.cd (hg s hs)).continuousWithinAt
  have dV (t : ℝ) (ht : a ≤ t) : HasDerivAt V (D (w.state t)) t :=
    E.deriv (st t ht) (goodt t ht)
  obtain ⟨l,hv⟩ := tail_limit (g := fun t => D (w.state t)) dV
    (fun t ht => E.nonpos (goodt t ht) (ha t ht).1.2) (fun t ht => E.nonneg (goodt t ht))
  have hd := bar V D dc dV hv
  have hr : Tendsto w.R atTop (𝓝 0) := by
    let K' := K ∩ {s : State | p.T s.2.1 ≤ p.L}
    have hc : ContinuousOn (fun s : State => p.T s.2.1) K := by
      unfold T
      exact ContinuousOn.div (by fun_prop) (by unfold H; fun_prop) fun s hs =>
        (p.hH (good.rb p (hg s hs))).ne'
    have hc' : IsCompact K' := hK.of_isClosed_subset
      (hc.preimage_isClosed_of_isClosed hK.isClosed (isClosed_Iic (a := p.L))) inter_subset_left
    exact tendsto_zero_on_compact hc' (w := w.state) hk D (fun s => s.2.1)
      (dc.mono inter_subset_left) (by fun_prop) (fun s hs he =>
        (E.strict (hg s hs.1) hs.2 he.ge).1) hd
  let dR := fun s : State => p.dr s.1 s.2.1
  have hrc : Continuous dR := by unfold dR dr H; fun_prop
  have hdr := bar w.R dR hrc.continuousOn (fun t ht => (st t ht).r) hr
  have hx : Tendsto w.X atTop (𝓝 0) := by
    apply tendsto_zero_on_compact hK hw' (fun s => |dR s|+|s.2.1|) Prod.fst
      (by fun_prop) continuous_fst
    · intro s _ he
      have e1 : s.2.1 = 0 := abs_eq_zero.mp (by linarith [abs_nonneg (dR s),abs_nonneg s.2.1])
      have e2 : dR s = 0 := abs_eq_zero.mp (by linarith [abs_nonneg (dR s),abs_nonneg s.2.1])
      unfold dR at e2
      rwa [e1,p.dr_zero] at e2
    · simpa only [Flow.state,pack,abs_zero,add_zero] using hdr.abs.add hr.abs
  let dX := lift3 p.dx
  have hxc : Continuous dX := by unfold dX lift3 dx H; fun_prop
  have hdx := bar w.X dX hxc.continuousOn (fun t ht => (st t ht).x) hx
  have hz : Tendsto (fun t => w.Z t-1) atTop (𝓝 0) := by
    apply tendsto_zero_on_compact hK hw' (fun s => |dX s|+|s.1|+|s.2.1|) (fun s => s.2.2-1)
      (by fun_prop) (by fun_prop)
    · intro s _ he
      have h1 := abs_nonneg (dX s)
      have h2 := abs_nonneg s.1
      have h3 := abs_nonneg s.2.1
      have e1 : s.2.1 = 0 := abs_eq_zero.mp (by linarith)
      have e2 : s.1 = 0 := abs_eq_zero.mp (by linarith)
      have e3 : dX s = 0 := abs_eq_zero.mp (by linarith)
      unfold dX lift3 at e3
      rw [e1,e2,p.dx_zero] at e3
      linarith only [(mul_eq_zero.mp e3).resolve_left (mul_pos p.hm p.hL).ne']
    · simpa only [Flow.state,pack,abs_zero,add_zero] using (hdx.abs.add hx.abs).add hr.abs
  have hz' : Tendsto w.Z atTop (𝓝 1) := by
    simpa only [sub_add_cancel,zero_add] using hz.add_const 1
  exact hx.prodMk_nhds (hr.prodMk_nhds hz')

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture
set_option maxHeartbeats 2000000

open Coeff

theorem stability_of_energy {q : Rates} {p : Coeff} (c : Linked q p) (E : p.Energy) :
    ∃ e : Population, q.IsEndemic e ∧
      (∀ y : Population, q.IsEndemic y → y = e) ∧ q.GAS e := by
  have ha : p.Attracts := fun w h => E.converge w (w.confined h)
  have he := c.return_GAS c.path E.stability ha
  exact ⟨_,c.endemic,Linked.unique_of_attracts q he,he⟩

end Bio.sairs_global_stability_conjecture
end

/-! ## 7. Quadratic and entropy inequalities -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Real

def ent (x : ℝ) := x-1-log x

theorem ent_zero : ent 1 = 0 := by simp [ent]
theorem ent_nonneg {x : ℝ} (h : 0 < x) : 0 ≤ ent x := sub_nonneg.mpr (log_le_sub_one_of_pos h)
theorem ent_eq {x : ℝ} (h : 0 < x) (h0 : ent x ≤ 0) : x = 1 := by
  by_contra hn
  exact (not_lt.mpr h0) (sub_pos.mpr (log_lt_sub_one_of_pos h hn))
theorem ent_deriv {f : ℝ → ℝ} {a t : ℝ} (h : HasDerivAt f a t) (hp : 0 < f t) :
    HasDerivAt (fun s => ent (f s)) ((1-1/f t)*a) t := by
  apply ((h.sub_const 1).sub (h.log hp.ne')).congr_deriv
  ring

theorem sq_zero {x : ℝ} (h : x^2 ≤ 0) : x = 0 := by
  by_contra hn; exact (not_lt.mpr h) (sq_pos_of_ne_zero hn)

theorem sq_zero_mul {a x : ℝ} (ha : 0 < a) (h : a*x^2 ≤ 0) : x = 0 :=
  sq_zero (nonpos_of_mul_nonpos_right h ha)

theorem ent_mul_zero {a x : ℝ} (ha : 0 < a) (hx : 0 < x) (h : a*ent x ≤ 0) : x = 1 :=
  ent_eq hx (nonpos_of_mul_nonpos_right h ha)

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def η (p : Coeff) := p.m * p.l / p.D
def q (p : Coeff) := p.l * (p.σ + p.g) / p.D
def B (p : Coeff) := 1 - p.q
def d₀ (p : Coeff) := 4 * (p.q + p.η) * p.M / (3*p.l)
def d (p : Coeff) (r : ℝ) := p.d₀ * (p.l * p.H r / (r + p.l))

theorem hη (p : Coeff) : 0 < p.η := div_pos (mul_pos p.hm p.hl) p.hD
theorem hq (p : Coeff) : 0 ≤ p.q :=
  div_nonneg (mul_nonneg p.hl.le (add_nonneg p.hσ p.hg)) p.hD.le
theorem hq' (p : Coeff) (hk : p.h < p.k) : 0 < p.q := by
  have he : 0 < p.σ := by
    unfold σ
    rw [p.finite_rate (hk.le.trans p.hka)]
    exact mul_pos (mul_pos p.ha p.hb) (one_div_pos.mpr p.hh)
  exact div_pos (mul_pos p.hl (add_pos_of_pos_of_nonneg he p.hg)) p.hD
theorem hd₀ (p : Coeff) : 0 < p.d₀ := by
  have := p.hq
  have := p.hη
  have := p.hM
  have := p.hl
  unfold d₀
  positivity

theorem k2M (p : Coeff) : p.k ≤ 2*p.M := by linarith [p.sum, p.hka, p.hnM]

theorem Hbounds (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k) {r : ℝ} (hr : -p.n ≤ r) :
    p.M * p.H r ≤ r + p.l ∧ r+p.l ≤ p.h*p.H r := by
  constructor
  · have eq : (r+p.l-p.M*p.H r)*p.h = (r+p.n)*(p.h-p.M) := by
      unfold l σ H
      rw [p.finite_rate (hk.le.trans p.hka),← p.sum, ← p.prod]
      field_simp [p.hh.ne']
      ring
    have e := mul_nonneg (show 0 ≤ r+p.n by linarith) (sub_nonneg.mpr big.le)
    rw [← eq] at e
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_left e p.hh)
  · have h : p.h*p.H r = p.h+r := by
      unfold H; rw [p.finite_rate (hk.le.trans p.hka)]; field_simp [p.hh.ne']
    linarith [p.lH big]

theorem Bpos (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k) : 0 < p.B := by
  unfold B q
  apply sub_pos.mpr
  rw [div_lt_iff₀ p.hD]
  have e : p.h*p.σ = p.a*p.b := by
    unfold σ; rw [p.finite_rate (hk.le.trans p.hka)]; field_simp [p.hh.ne']
  have hi : 0 < p.σ := by
    unfold σ; rw [p.finite_rate (hk.le.trans p.hka)]
    exact mul_pos (mul_pos p.ha p.hb) (one_div_pos.mpr p.hh)
  have i := p.lH big
  unfold D
  nlinarith only [e, mul_lt_mul_of_pos_right i hi, mul_le_mul_of_nonneg_left
    (i.trans hk).le p.hg]

theorem Bsmall (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (hi : p.n ≤ 4*p.m) : p.B ≤ 2*p.η := by
  have he : p.a*p.b - p.l*p.σ = p.a*p.b * ((p.h-p.M)*(p.h-p.n)) / p.h^2 := by
    unfold l σ
    rw [p.finite_rate (hk.le.trans p.hka),← p.sum, ← p.prod]
    field_simp [p.hh.ne']
    ring
  have h2 := hk.trans_le p.k2M
  have h3 : 4*((p.h-p.M)*(p.h-p.n)) ≤ p.h^2 := by
    have hh := p.hnM.trans_lt big
    have hs : p.h-p.M + (p.h-p.n) ≤ p.h := by linarith [p.sum, p.hka]
    nlinarith only [sq_nonneg ((p.h-p.M)-(p.h-p.n)),
      mul_self_le_mul_self (show 0 ≤ p.h-p.M + (p.h-p.n) by linarith) hs]
  have hh : p.a*p.b-p.l*p.σ ≤ p.m*p.l := by
    rw [he, div_le_iff₀ (sq_pos_of_pos p.hh)]
    have hmn : p.a*p.b ≤ 4*(p.m*p.l) := by
      rw [← p.prod]
      nlinarith only [mul_le_mul (p.Ml big).le hi p.hn.le p.hl.le]
    nlinarith only [mul_le_mul_of_nonneg_left h3 (mul_pos p.ha p.hb).le,
      mul_le_mul_of_nonneg_right hmn (sq_nonneg p.h)]
  have he2 : p.g*(p.k-p.l) ≤ p.m*p.l := by
    exact mul_le_mul p.hgm (by linarith [p.Ml big, p.k2M])
      (by linarith [p.lH big]) p.hm.le
  unfold B q η
  rw [← mul_div_assoc, le_div_iff₀ p.hD, sub_mul, div_mul_cancel₀ _ p.hD.ne']
  unfold D
  linarith

theorem paramBounds (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (caseD : p.m*p.C < p.D) (hi : p.n ≤ 4*p.m) :
    p.η ≤ 2*p.q ∧ p.q ≤ 5*p.η := by
  constructor
  · have e : p.η < 1 := by
      rw [η, div_lt_one p.hD]
      exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left (show p.l ≤ p.C by
        unfold l C; linarith [p.hσ,p.hg]) p.hm.le) caseD
    have eq1 : p.h*p.σ = p.a*p.b := by
      unfold σ; rw [p.finite_rate (hk.le.trans p.hka)]; field_simp [p.hh.ne']
    have h2 : 1 ≤ 2*p.q := by
      unfold q
      rw [← mul_div_assoc, le_div_iff₀ p.hD]
      unfold D
      linarith only [mul_le_mul_of_nonneg_right (show p.h ≤ 2*p.l by linarith [p.k2M, p.Ml big]) p.hσ, mul_le_mul_of_nonneg_right
        (show p.k ≤ 2*p.l by linarith [p.k2M, p.Ml big]) p.hg,eq1]
    exact e.le.trans h2
  · have eq := mul_le_mul_of_nonneg_left
      (show p.σ+p.g ≤ 5*p.m by linarith [p.σn big,p.hgm]) p.hl.le
    unfold q η
    rw [← mul_div_assoc, div_le_div_iff_of_pos_right p.hD]
    linarith

theorem dBound (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    {r : ℝ} (hr : -p.n < r) : 9*(p.q+p.η-p.d r)^2 ≤ (p.q+p.η)^2 := by
  obtain ⟨hl,hu⟩ := p.Hbounds big hk hr.le
  have hb : -p.b < r := by linarith [p.nlb]
  have h1 := mul_le_mul_of_nonneg_right (hk.le.trans p.k2M) (p.hH hb).le
  have hp := add_pos_of_nonneg_of_pos p.hq p.hη
  have hrp := p.hrl hb
  have le : 3*p.d r ≤ 4*(p.q+p.η) := by
    have heq : p.d r = 4*(p.q+p.η)*p.M*p.H r/(3*(r+p.l)) := by
      unfold d d₀
      field_simp [p.hl.ne',hrp.ne']
    rw [heq, ← mul_div_assoc]
    field_simp [hrp]
    exact hl
  have ge : 2*(p.q+p.η) ≤ 3*p.d r := by
    have heq : p.d r = 4*(p.q+p.η)*p.M*p.H r/(3*(r+p.l)) := by
      unfold d d₀
      field_simp [p.hl.ne',hrp.ne']
    rw [heq, ← mul_div_assoc]
    field_simp [hrp]
    nlinarith only [hu.trans h1,mul_le_mul_of_nonneg_left (hu.trans h1) hp.le]
  nlinarith only [mul_nonneg (sub_nonneg.mpr le) (sub_nonneg.mpr ge)]

theorem posQuadratic (a b c x y : ℝ) (hb : 0 < b) (hd : c^2 < 4*a*b)
    (h : a*x^2+b*y^2+c*x*y ≤ 0) : x = 0 ∧ y = 0 := by
  have h0 := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ 4*b by positivity) h
  have hx : x = 0 := by
    by_contra hn
    have h1 := mul_pos (sub_pos.mpr hd) (sq_pos_of_ne_zero hn)
    nlinarith only [h1,h0,sq_nonneg (2*b*y+c*x)]
  subst x
  simp at h
  exact ⟨rfl, by nlinarith [nonpos_of_mul_nonpos_right h hb]⟩

theorem highDiss (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (caseD : p.m*p.C < p.D) (hi : p.n ≤ 4*p.m) {r : ℝ} (hr : -p.n < r)
    (u w e : ℝ) (h : (u+p.η*w)*(u+w-p.B*e)-p.d r*u*w-p.η*p.B*(w-e)*e ≤ 0) :
    u = 0 ∧ w = 0 ∧ e = 0 := by
  have hp := p.hη
  have hq := p.hq' hk
  have hB := p.Bpos big hk
  have eq : 4*p.η*((u+p.η*w)*(u+w-p.B*e)-p.d r*u*w-p.η*p.B*(w-e)*e)
      = (4*p.η-p.B)*u^2 + 4*p.η^2*p.q*w^2 +
        (4*p.η*(p.q+p.η-p.d r))*u*w + p.B*(2*p.η*(e-w)-u)^2 := by
    unfold B; ring
  have neg := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ 4*p.η by positivity) h
  rw [eq] at neg
  obtain ⟨ha,hb⟩ := p.paramBounds big hk caseD hi
  have h1 : (p.q+p.η)^2 ≤ 9*(p.q*p.η) := by
    nlinarith only [mul_le_mul_of_nonneg_right ha hp.le, mul_le_mul_of_nonneg_left hb hq.le]
  have h2 : (p.q+p.η-p.d r)^2 ≤ p.q*p.η := by linarith [p.dBound big hk hr]
  have h3 : (p.q+p.η-p.d r)^2 < (4*p.η-p.B)*p.q := by
    nlinarith only [h2,mul_le_mul_of_nonneg_right (p.Bsmall big hk hi) hq.le, mul_pos hp hq]
  have disc : (4*p.η*(p.q+p.η-p.d r))^2 < 4*(4*p.η-p.B)*(4*p.η^2*p.q) := by
    nlinarith only [mul_lt_mul_of_pos_left h3 (show 0 < 16*p.η^2 by positivity)]
  have h4 := posQuadratic _ _ _ u w (by positivity) disc
    (by linarith only [neg,mul_nonneg hB.le (sq_nonneg (2*p.η*(e-w)-u))])
  obtain ⟨rfl,rfl⟩ := h4
  simp at h
  have hl : 0 < p.η*p.B := mul_pos hp hB
  refine ⟨rfl,rfl,?_⟩
  by_contra hne
  nlinarith only [h,mul_pos hl (sq_pos_of_ne_zero hne)]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def Y (p : Coeff) (r z : ℝ) := p.W r z / p.l
def e (p : Coeff) (r z : ℝ) := p.Y r z - z
def U₃ (p : Coeff) (x r z : ℝ) := x/p.L+p.η*(p.Y r z-1)
def dY (p : Coeff) (x r z : ℝ) := p.force r z*x/p.l
def dU₃ (p : Coeff) (x r z : ℝ) := -p.m*(x/p.L+(p.Y r z-1)-p.B*p.e r z)

theorem e_eq (p : Coeff) (r z : ℝ) : p.e r z = dz r z/p.l := by
  unfold e Y W dz; field_simp [p.hl.ne']; ring

theorem hY (p : Coeff) {x r z : ℝ} (h : p.good x r z) : 0 < p.Y r z :=
  div_pos (good.W p h) p.hl

theorem dU₃_eq (p : Coeff) (x r z : ℝ) :
    p.dx x r z/p.L + p.η*p.dY x r z = p.dU₃ x r z := by
  unfold dU₃ dY dx force η K B q e Y W
  field_simp [p.hL.ne',p.hl.ne',p.hD.ne']
  ring

def highD (p : Coeff) (x r z : ℝ) :=
  p.U₃ x r z*p.dU₃ x r z/p.m +
    p.d₀*p.l/p.L*(1-1/p.Y r z)*p.dY x r z +
    p.η*p.B/p.l*(z-1)*dz r z

theorem highD_eq (p : Coeff) {x r z : ℝ} (h : p.good x r z) :
    -p.highD x r z = (x/p.L+p.η*(p.Y r z-1))*(x/p.L+(p.Y r z-1)-p.B*p.e r z)
      - p.d r*(x/p.L)*(p.Y r z-1)-p.η*p.B*(p.Y r z-1-p.e r z)*p.e r z := by
  have he : p.d₀*p.l/p.L*(1-1/p.Y r z)*p.dY x r z =
      p.d r*(x/p.L)*(p.Y r z-1) := by
    unfold d dY force
    field_simp [p.hL.ne',p.hl.ne',(p.hY h).ne',(p.hrl (good.rb p h)).ne']
    unfold Y W
    field_simp [p.hl.ne']
  have hi : p.Y r z-1-p.e r z = z-1 := by unfold e; ring
  unfold highD U₃ dU₃
  rw [he,hi,p.e_eq]
  field_simp [p.hm.ne',p.hl.ne',p.hL.ne']
  ring

theorem high_loss (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (caseD : p.m*p.C < p.D) (hi : p.n ≤ 4*p.m)
    {x r z : ℝ} (h : p.good x r z) (ht : 0 ≤ p.highD x r z) :
    r = 0 ∧ p.highD x r z = 0 := by
  have e := p.highD_eq h
  obtain ⟨hu,hw,he⟩ := p.highDiss big hk caseD hi h.2.1 (x/p.L) (p.Y r z-1) (p.e r z)
    (by rw [← e]; exact neg_nonpos.mpr ht)
  rw [hu,hw,he] at e
  simp at e
  rw [p.e_eq,div_eq_zero_iff] at he
  exact ⟨(mul_eq_zero.mp (he.resolve_right p.hl.ne')).resolve_right h.2.2.ne',e⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 8. The two filters for h ≤ M, including the singular case -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

/-- A common quadratic storage form. -/
def quad (a b c y s : ℝ) := (a*y^2 + 2*b*s*y + c*s^2)/2

theorem quadTest (a b c y s : ℝ) (ha : 0 < a) (hd : b^2 < a*c) :
    0 ≤ quad a b c y s ∧ (quad a b c y s ≤ 0 → y = 0 ∧ s = 0) := by
  have he : quad a b c y s ≤ 0 → s = 0 ∧ y = 0 := by
    intro h
    apply posQuadratic c a (2*b) s y ha (by nlinarith only [hd])
    unfold quad at h
    linarith
  constructor
  · by_contra! h
    obtain ⟨rfl,rfl⟩ := he h.le
    simp [quad] at h
  · exact fun h => (he h).symm

/-- Derivative of the scaled entropy in the case h ≤ a. -/
def entD (p : Coeff) (x r z : ℝ) := p.h^2/p.K *
  ((1-1/p.force r z)*p.df x r z + (p.l/p.h-1)*(1-1/z)*dz r z)

theorem entD_bound (p : Coeff) (small : p.h ≤ p.M) {x r z : ℝ} (h : p.good x r z) :
    p.entD x r z ≤ (x/p.K)*(dz r z+p.h*(z-1)) := by
  have hf := good.force p h
  have hz := h.2.2
  have hk := p.hK
  have hh := p.hh
  have he : p.entD x r z = (x/p.K)*(dz r z+p.h*(z-1))
      - (p.l/p.h-1)*p.h*(dz r z)^2/(p.K*z*p.force r z) := by
    unfold entD df dv
    field_simp [hk.ne',hh.ne',hz.ne',hf.ne']
    rw [p.force_eq,p.finite_rate (by linarith [p.sum,p.hn])]
    field_simp [hh.ne']
    ring
  have hc := p.small_l small
  rw [he]
  exact sub_le_self _ (by positivity)

def s₁ (p : Coeff) (x r z : ℝ) := -p.aux x r z / p.d₁
def y₁ (p : Coeff) (x r z : ℝ) := z-1-p.m*p.s₁ x r z
def v₁ (p : Coeff) (x r z : ℝ) := dz r z - p.m*p.y₁ x r z
def q₁ (p : Coeff) (y s : ℝ) :=
  quad (p.C+p.U) (p.D+p.ω) (p.C*p.ω+p.U*p.D) y s
def q₁D (p : Coeff) (v y s : ℝ) :=
  (p.C+p.U)*y*v + (p.D+p.ω)*(y*y+s*v) + (p.C*p.ω+p.U*p.D)*s*y

theorem q₁test (p : Coeff) (small : p.h ≤ p.M) (y s : ℝ) :
    0 ≤ p.q₁ y s ∧ (p.q₁ y s ≤ 0 → y = 0 ∧ s = 0) := by
  have hc := p.hC
  have hu := p.hU
  have hw := p.hω
  have hd := p.hD
  have hb := p.hB₁ small
  apply quadTest _ _ _ _ _ (by positivity)
  have e : 0 < p.C^2*p.ω+p.U^2*p.D+(p.D+p.ω)*p.B₁ := by positivity
  unfold B₁ at e
  nlinarith only [e]

theorem filter_id (p : Coeff) (h : p.d₁ ≠ 0) (x r z : ℝ) :
    -x/p.K = p.v₁ x r z + p.C*p.y₁ x r z + p.D*p.s₁ x r z ∧
    dz r z+p.h*(z-1) = p.v₁ x r z + p.U*p.y₁ x r z + p.ω*p.s₁ x r z := by
  have he : p.s₁ x r z*p.d₁ = -p.aux x r z := div_mul_cancel₀ _ h
  unfold d₁ aux c at he
  unfold v₁ y₁ U ω
  constructor
  · rw [neg_div]; linarith only [he]
  · ring

theorem filter_loss (p : Coeff) (v y s : ℝ) :
    (v+p.C*y+p.D*s)*(v+p.U*y+p.ω*s) =
    p.q₁D v y s + v^2+p.B₁*y^2+p.D*p.ω*s^2 := by
  unfold q₁D B₁; ring

theorem diss₁ (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ ≠ 0)
    {x r z : ℝ} (h : p.good x r z)
    (ht : 0 ≤ p.entD x r z + p.q₁D (p.v₁ x r z) (p.y₁ x r z) (p.s₁ x r z)) :
    r = 0 ∧ p.entD x r z + p.q₁D (p.v₁ x r z) (p.y₁ x r z) (p.s₁ x r z) = 0 := by
  obtain ⟨h1,h2⟩ := p.filter_id hd x r z
  have h3 := p.filter_loss (p.v₁ x r z) (p.y₁ x r z) (p.s₁ x r z)
  rw [← h1,← h2,neg_div,neg_mul] at h3
  have he := p.entD_bound small h
  have hv := sq_nonneg (p.v₁ x r z)
  have hy := mul_nonneg (p.hB₁ small).le (sq_nonneg (p.y₁ x r z))
  have hs := mul_nonneg (mul_pos p.hD p.hω).le (sq_nonneg (p.s₁ x r z))
  have ey : p.y₁ x r z = 0 := by
    by_contra hn
    linarith only [h3,he,ht,hv,hs,mul_pos (p.hB₁ small) (sq_pos_of_ne_zero hn)]
  have ev : p.v₁ x r z = 0 := by
    by_contra hn
    linarith only [h3,he,ht,hy,hs,sq_pos_of_ne_zero hn]
  refine ⟨?_,by linarith only [h3,he,ht,hv,hy,hs]⟩
  unfold v₁ dz at ev
  rw [ey,mul_zero,sub_zero] at ev
  exact (mul_eq_zero.mp ev).resolve_right h.2.2.ne'

/-- The singular filter case needs no division by d₁. -/
def P₂ (p : Coeff) := p.U^2/(p.m*p.h*p.c) + 1/(p.h+p.c)
def q₂ (p : Coeff) (a b : ℝ) := quad (p.h+p.c) (-1) p.P₂ b a
def q₂D (p : Coeff) (v a b : ℝ) :=
  (p.h+p.c)*b*v - (-p.m*a*b+a*v) - p.P₂*p.m*a^2

theorem hc_zero (p : Coeff) (hd : p.d₁ = 0) : 0 < p.c := by
  have h : p.m*p.c = p.D := by unfold d₁ at hd; linarith
  exact pos_of_mul_pos_right (h.symm ▸ p.hD) p.hm.le

theorem q₂test (p : Coeff) (hd : p.d₁ = 0) (a b : ℝ) :
    0 ≤ p.q₂ a b ∧ (p.q₂ a b ≤ 0 → b = 0 ∧ a = 0) := by
  have hc := p.hc_zero hd
  have hh := p.hh
  have hm := p.hm
  have hu := p.hU
  apply quadTest _ _ _ _ _ (by positivity)
  unfold P₂
  rw [mul_add,mul_one_div_cancel (by positivity : p.h+p.c ≠ 0)]
  linarith [show 0 < (p.h+p.c)*(p.U^2/(p.m*p.h*p.c)) by positivity]

theorem diss₂ (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ = 0)
    {x r z : ℝ} (h : p.good x r z)
    (ht : 0 ≤ p.entD x r z + p.q₂D (dz r z) (p.aux x r z) (z-1)) :
    r = 0 ∧ p.entD x r z + p.q₂D (dz r z) (p.aux x r z) (z-1) = 0 := by
  have hc := p.hc_zero hd
  have hh := p.hh
  have hm := p.hm
  have hu := p.hU
  have hb : p.U^2 < 4*(p.P₂*p.m)*(p.h*p.c) := by
    have he : p.P₂*(p.m*p.h*p.c) = p.U^2 + (p.m*p.h*p.c)/(p.h+p.c) := by
      unfold P₂
      rw [add_mul,div_mul_cancel₀ _ (by positivity : p.m*p.h*p.c ≠ 0)]
      ring
    nlinarith only [he, sq_nonneg p.U, show 0 < (p.m*p.h*p.c)/(p.h+p.c) by positivity]
  have e := (quadTest (p.h*p.c) (-p.U/2) (p.P₂*p.m) (z-1) (p.aux x r z)
    (by positivity) (by linarith)).1
  unfold quad U at e
  have he := p.entD_bound small h
  have hi : (x/p.K)*(dz r z+p.h*(z-1)) + p.q₂D (dz r z) (p.aux x r z) (z-1) =
      -(dz r z)^2-(p.h*p.c*(z-1)^2+2*(-(p.m+p.h)/2)*p.aux x r z*(z-1)+
      p.P₂*p.m*(p.aux x r z)^2) := by
    unfold q₂D aux
    ring
  have hv := sq_nonneg (dz r z)
  refine ⟨?_,by linarith only [hi,e,ht,he,hv]⟩
  by_contra hn
  linarith only [hi,e,ht,he,sq_pos_of_ne_zero (show dz r z ≠ 0 from mul_ne_zero hn h.2.2.ne')]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def entV (p : Coeff) (r z : ℝ) :=
  p.h^2/p.K*(ent (p.force r z)+(p.l/p.h-1)*ent z)

theorem entV_test (p : Coeff) (small : p.h ≤ p.M) {x r z : ℝ} (h : p.good x r z) :
    0 ≤ p.entV r z ∧ (p.entV r z ≤ 0 → p.force r z = 1) := by
  have a := ent_nonneg (good.force p h)
  have b := mul_nonneg (p.small_l small) (ent_nonneg h.2.2)
  have c := div_pos (sq_pos_of_pos p.hh) p.hK
  exact ⟨mul_nonneg c.le (add_nonneg a b),fun he => ent_eq (good.force p h)
    ((le_add_of_nonneg_right b).trans (nonpos_of_mul_nonpos_right he c))⟩

theorem entV_zero (p : Coeff) : p.entV 0 1 = 0 := by simp [entV,force,H,ent_zero]

theorem Step.entVD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.entV (R u) (Z u)) (p.entD (X t) (R t) (Z t)) t := by
  apply (((ent_deriv s.forceD (good.force p h)).add
    ((ent_deriv s.z h.2.2).const_mul (p.l/p.h-1))).const_mul (p.h^2/p.K)).congr_deriv
  unfold entD; ring

theorem Step.auxD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.aux (X u) (R u) (Z u))
      (-p.m*p.aux (X t) (R t) (Z t)-p.d₁*(Z t-1)) t :=
  (((s.x.div_const p.K).add s.vD).add ((s.z.sub_const 1).const_mul p.c)).congr_deriv
    (p.daux _ _ _)

theorem filter_origin (p : Coeff) (small : p.h ≤ p.M) {x r z : ℝ}
    (hf : p.force r z = 1) (ha : p.aux x r z = 0) (hz : z-1 = 0) : (x,r,z) = star := by
  have e := sub_eq_zero.mp hz
  have hr : r = 0 := by simpa [force,H,e,p.finite_rate (by linarith [p.sum,p.hn]),p.hh.ne'] using hf
  have hx : x = 0 := by simpa [aux,hr,e,dz,p.hK.ne'] using ha
  rw [hx,hr,e]; rfl

theorem Step.s₁D {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (hd : p.d₁ ≠ 0) :
    HasDerivAt (fun u => p.s₁ (X u) (R u) (Z u)) (p.y₁ (X t) (R t) (Z t)) t := by
  apply (s.auxD.neg.div_const p.d₁).congr_deriv
  unfold y₁ s₁
  field_simp [hd]
  ring

theorem Step.y₁D {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (hd : p.d₁ ≠ 0) :
    HasDerivAt (fun u => p.y₁ (X u) (R u) (Z u)) (p.v₁ (X t) (R t) (Z t)) t :=
  (s.z.sub_const 1).sub ((s.s₁D hd).const_mul p.m)

theorem quad_deriv (a b c : ℝ) {y s : ℝ → ℝ} {v u t : ℝ}
    (hy : HasDerivAt y v t) (hs : HasDerivAt s u t) :
    HasDerivAt (fun r => quad a b c (y r) (s r))
      (a*y t*v+b*(u*y t+s t*v)+c*s t*u) t := by
  apply ((((squareD hy).const_mul a).add (((hs.const_mul (2*b)).mul hy))).add
    ((squareD hs).const_mul c) |>.div_const 2).congr_deriv
  ring

def filterV (p : Coeff) (x r z : ℝ) := p.entV r z + p.q₁ (p.y₁ x r z) (p.s₁ x r z)
def filterD (p : Coeff) (x r z : ℝ) :=
  p.entD x r z + p.q₁D (p.v₁ x r z) (p.y₁ x r z) (p.s₁ x r z)

theorem filterV_pos (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ ≠ 0)
    {x r z : ℝ} (h : p.good x r z) (he : p.filterV x r z ≤ 0) : (x,r,z) = star := by
  obtain ⟨a,b⟩ := p.entV_test small h
  obtain ⟨c,d⟩ := p.q₁test small (p.y₁ x r z) (p.s₁ x r z)
  unfold filterV at he
  obtain ⟨hy,hs⟩ := d (by linarith)
  have hz : z-1 = 0 := by simpa [y₁,hs] using hy
  exact p.filter_origin small (b (by linarith)) (by simpa [s₁,hd] using hs) hz

def filterEnergy (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ ≠ 0) : p.Energy where
  V := p.filterV
  Δ := p.filterD
  cv := by
    intro x r z h
    have hf := (good.force p h).ne'
    have hz := h.2.2.ne'
    unfold lift3 filterV entV ent q₁ quad y₁ s₁ aux dz force H
    fun_prop (disch := first | exact hf | exact hz)
  cd := by
    intro x r z h
    have hf := (good.force p h).ne'
    have hz := h.2.2.ne'
    unfold lift3 filterD entD df dv q₁D v₁ y₁ s₁ aux dz force H
    fun_prop (disch := first | exact hf | exact hz)
  zero := by simp [filterV,p.entV_zero,q₁,quad,y₁,s₁,aux,dz]
  positive := p.filterV_pos small hd
  deriv := by
    intro X R Z t s h
    exact (s.entVD h).add
      (quad_deriv (p.C+p.U) (p.D+p.ω) (p.C*p.ω+p.U*p.D) (s.y₁D hd) (s.s₁D hd))
  strict := fun h _ => p.diss₁ small hd h

def specialV (p : Coeff) (x r z : ℝ) := p.entV r z + p.q₂ (p.aux x r z) (z-1)
def specialD (p : Coeff) (x r z : ℝ) := p.entD x r z + p.q₂D (dz r z) (p.aux x r z) (z-1)

theorem specialV_pos (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ = 0)
    {x r z : ℝ} (h : p.good x r z) (he : p.specialV x r z ≤ 0) : (x,r,z) = star := by
  obtain ⟨a,b⟩ := p.entV_test small h
  obtain ⟨c,d⟩ := p.q₂test hd (p.aux x r z) (z-1)
  unfold specialV at he
  obtain ⟨hz,ha⟩ := d (by linarith)
  exact p.filter_origin small (b (by linarith)) ha hz

def specialEnergy (p : Coeff) (small : p.h ≤ p.M) (hd : p.d₁ = 0) : p.Energy where
  V := p.specialV
  Δ := p.specialD
  cv := by
    intro x r z h
    have hf := (good.force p h).ne'
    have hz := h.2.2.ne'
    unfold lift3 specialV entV ent q₂ quad aux dz force H
    fun_prop (disch := first | exact hf | exact hz)
  cd := by
    intro x r z h
    have hf := (good.force p h).ne'
    have hz := h.2.2.ne'
    unfold lift3 specialD entD df dv q₂D aux dz force H
    fun_prop (disch := first | exact hf | exact hz)
  zero := by simp [specialV,p.entV_zero,q₂,quad,aux,dz]
  positive := p.specialV_pos small hd
  deriv := by
    intro X R Z t s h
    apply ((s.entVD h).add (quad_deriv (p.h+p.c) (-1) p.P₂ (s.z.sub_const 1)
      s.auxD)).congr_deriv
    unfold specialD
    simp only [hd,zero_mul,sub_zero]
    unfold q₂D
    ring
  strict := fun h _ => p.diss₂ small hd h

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 9. The kinetic energy for h > M and D ≤ m C -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def B₂ (p : Coeff) := p.m^2+p.m*p.C-p.D
def Y₂ (p : Coeff) (x r z : ℝ) := -x/p.K-dz r z-p.D*(z-1)/p.m
def dY₂ (p : Coeff) (x r z : ℝ) := -p.m*p.Y₂ x r z-p.d₁*dz r z/p.m
def lam (p : Coeff) (r z : ℝ) := p.K*p.force r z
def dlam (p : Coeff) (x r z : ℝ) := p.K*p.df x r z

theorem hB₂ (p : Coeff) (hg : p.D ≤ p.m*p.C) : 0 < p.B₂ := by
  unfold B₂; linarith [sq_pos_of_pos p.hm]
theorem hlam (p : Coeff) {x r z : ℝ} (h : p.good x r z) : 0 < p.lam r z :=
  mul_pos p.hK (good.force p h)

theorem dY₂_eq (p : Coeff) (x r z : ℝ) :
    -p.dx x r z/p.K-p.dv x r z-p.D*dz r z/p.m = p.dY₂ x r z := by
  rw [neg_div,show -(p.dx x r z / p.K)-p.dv x r z =
    -(p.dx x r z/p.K+p.dv x r z) by ring, p.linear_part]
  unfold dY₂ Y₂ d₁ c
  field_simp [p.hK.ne',p.hm.ne']
  ring

theorem dvY (p : Coeff) (x r z : ℝ) :
    p.dv x r z = -p.lam r z*(p.Y₂ x r z + p.D*(z-1)/p.m) -
      (p.lam r z+p.l)*dz r z := by
  unfold Y₂ dv lam
  field_simp [p.hK.ne',p.hm.ne']
  ring

def kineticD (p : Coeff) (x r z : ℝ) :=
  (dz r z*p.dv x r z/p.lam r z - dz r z^2*p.dlam x r z/(2*p.lam r z^2))
    + p.D/p.m*(z-1)*dz r z + p.m/p.B₂*p.Y₂ x r z*p.dY₂ x r z

theorem kinetic_eq (p : Coeff) (hg : p.D ≤ p.m*p.C)
    {x r z : ℝ} (h : p.good x r z) :
    -p.kineticD x r z = (1-p.m^2/p.B₂)*dz r z^2 +
      (p.m^2/p.B₂)*(p.Y₂ x r z+dz r z)^2 +
      (p.l+p.dlam x r z/(2*p.lam r z))*dz r z^2/p.lam r z := by
  unfold kineticD dY₂
  rw [p.dvY]
  field_simp [p.hm.ne',(p.hB₂ hg).ne',(p.hlam h).ne']
  unfold B₂ d₁ c
  ring

theorem kinetic_loss (p : Coeff) (big : p.M < p.h) (hg : p.D ≤ p.m*p.C)
    {x r z : ℝ} (h : p.good x r z) (ht : 0 ≤ p.kineticD x r z) :
    r = 0 ∧ p.kineticD x r z = 0 := by
  have hb := p.hB₂ hg
  have hl := p.hlam h
  have h1 : 0 ≤ 1-p.m^2/p.B₂ := by
    rw [sub_nonneg,div_le_one hb]; unfold B₂; linarith
  have h2 : 0 < p.l+p.dlam x r z/(2*p.lam r z) := by
    have e : -p.b/2 < p.dlam x r z/(2*p.lam r z) := by
      rw [lt_div_iff₀ (by positivity : 0 < 2*p.lam r z)]
      unfold dlam lam
      nlinarith only [mul_pos p.hK (p.force_lb big h)]
    linarith [p.bl,p.hb]
  have e := p.kinetic_eq hg h
  have h3 := mul_nonneg h1 (sq_nonneg (dz r z))
  have h4 : 0 ≤ p.m^2/p.B₂*(p.Y₂ x r z+dz r z)^2 := by positivity
  have h5 : 0 ≤ (p.l+p.dlam x r z/(2*p.lam r z))*dz r z^2/p.lam r z := by positivity
  refine ⟨?_,by linarith⟩
  by_contra hn
  have he := div_pos (mul_pos h2 (sq_pos_of_ne_zero
    (show dz r z ≠ 0 from mul_ne_zero hn h.2.2.ne'))) hl
  linarith only [e,ht,h3,h4,he]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def kineticV (p : Coeff) (x r z : ℝ) :=
  (1/(2*p.lam r z))*(dz r z)^2 + (p.D/(2*p.m))*(z-1)^2 +
    (p.m/(2*p.B₂))*p.Y₂ x r z ^ 2

theorem Step.Y₂D {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.Y₂ (X u) (R u) (Z u)) (p.dY₂ (X t) (R t) (Z t)) t := by
  apply (((s.x.neg.div_const p.K).sub s.vD).sub
    (((s.z.sub_const 1).const_mul p.D).div_const p.m)).congr_deriv
  exact p.dY₂_eq _ _ _

theorem kineticV_deriv (p : Coeff) {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.kineticV (X u) (R u) (Z u)) (p.kineticD (X t) (R t) (Z t)) t := by
  have hd : HasDerivAt (fun u => p.lam (R u) (Z u)) (p.dlam (X t) (R t) (Z t)) t :=
    s.forceD.const_mul p.K
  have hn := (mul_pos two_pos (p.hlam h)).ne'
  apply (((((hasDerivAt_const t (1 : ℝ)).div (hd.const_mul 2) hn).mul (squareD s.vD)).add
    ((squareD (s.z.sub_const 1)).const_mul (p.D/(2*p.m)))).add
    ((squareD s.Y₂D).const_mul (p.m/(2*p.B₂)))).congr_deriv
  simp only [Pi.div_apply]
  unfold kineticD
  field_simp [(p.hlam h).ne']
  ring

theorem kineticV_pos (p : Coeff) (hg : p.D ≤ p.m*p.C) {x r z : ℝ} (h : p.good x r z)
    (hp : p.kineticV x r z ≤ 0) : (x,r,z) = star := by
  have ha := div_pos one_pos (mul_pos two_pos (p.hlam h))
  have hb := div_pos p.hD (mul_pos two_pos p.hm)
  have hc := div_pos p.hm (mul_pos two_pos (p.hB₂ hg))
  have a := mul_nonneg ha.le (sq_nonneg (dz r z))
  have b := mul_nonneg hb.le (sq_nonneg (z-1))
  have c := mul_nonneg hc.le (sq_nonneg (p.Y₂ x r z))
  unfold kineticV at hp
  have hv : dz r z = 0 := sq_zero_mul ha (by linarith only [hp,b,c])
  have hz : z = 1 := sub_eq_zero.mp (sq_zero_mul hb (by linarith only [hp,a,c]))
  have hy : p.Y₂ x r z = 0 := sq_zero_mul hc (by linarith only [hp,a,b])
  have hr := (mul_eq_zero.mp hv).resolve_right h.2.2.ne'
  have hx : x = 0 := by
    unfold Y₂ at hy
    rw [hv,hz] at hy
    simpa [p.hK.ne'] using hy
  rw [hx,hr,hz]; rfl

def kineticEnergy (p : Coeff) (big : p.M < p.h) (hg : p.D ≤ p.m*p.C) : p.Energy where
  V := p.kineticV
  Δ := p.kineticD
  cv := by
    intro x r z h
    have hl := p.hlam h
    unfold lift3 kineticV Y₂ lam force H dz
    fun_prop (disch := exact (mul_pos two_pos hl).ne')
  cd := by
    intro x r z h
    have hl := p.hlam h
    unfold lift3 kineticD dY₂ Y₂ dlam lam df dv force H dz
    fun_prop (disch := first | exact hl.ne' | exact (mul_pos two_pos hl).ne' |
      exact (mul_pos two_pos (sq_pos_of_pos hl)).ne')
  zero := by simp [kineticV,Y₂,dz]
  positive := p.kineticV_pos hg
  deriv := p.kineticV_deriv
  strict := fun h _ => p.kinetic_loss big hg h

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 10. A quadratic estimate for M < h < k and n ≤ 4m -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def highV (p : Coeff) (x r z : ℝ) :=
  p.U₃ x r z ^ 2 / (2*p.m) + p.d₀*p.l/p.L*ent (p.Y r z) +
    p.η*p.B/(2*p.l)*(z-1)^2

theorem Step.YD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.Y (R u) (Z u)) (p.dY (X t) (R t) (Z t)) t := s.WD.div_const p.l

theorem Step.U₃D {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) :
    HasDerivAt (fun u => p.U₃ (X u) (R u) (Z u)) (p.dU₃ (X t) (R t) (Z t)) t :=
  ((s.x.div_const p.L).add ((s.YD.sub_const 1).const_mul p.η)).congr_deriv (p.dU₃_eq _ _ _)

theorem highV_deriv (p : Coeff) {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.highV (X u) (R u) (Z u)) (p.highD (X t) (R t) (Z t)) t := by
  apply ((((squareD s.U₃D).div_const (2*p.m)).add
    ((ent_deriv s.YD (p.hY h)).const_mul (p.d₀*p.l/p.L))).add
    ((squareD (s.z.sub_const 1)).const_mul (p.η*p.B/(2*p.l)))).congr_deriv
  unfold highD
  ring

theorem highV_pos (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    {x r z : ℝ} (h : p.good x r z) (hp : p.highV x r z ≤ 0) : (x,r,z) = star := by
  have h₀ := p.hY h
  have h₁ := p.hm
  have h₂ : 0 < p.d₀*p.l/p.L := div_pos (mul_pos p.hd₀ p.hl) p.hL
  have h₃ : 0 < p.η*p.B/(2*p.l) := div_pos (mul_pos p.hη (p.Bpos big hk))
    (mul_pos two_pos p.hl)
  unfold highV at hp
  have a : 0 ≤ p.U₃ x r z ^ 2 / (2*p.m) := by positivity
  have b := mul_nonneg h₂.le (ent_nonneg h₀)
  have c := mul_nonneg h₃.le (sq_nonneg (z-1))
  have hz : z = 1 := sub_eq_zero.mp (sq_zero_mul h₃ (by linarith only [hp,a,b]))
  have hy : p.Y r z = 1 := ent_mul_zero h₂ h₀ (by linarith only [hp,a,c])
  have hu : p.U₃ x r z = 0 := by
    have e : p.U₃ x r z ^ 2 / (2*p.m) ≤ 0 := by linarith only [hp,b,c]
    rw [div_le_iff₀ (mul_pos two_pos h₁),zero_mul] at e
    exact sq_zero e
  have hx : x = 0 := by
    unfold U₃ at hu
    simpa [hy,p.hL.ne'] using hu
  have hr : r = 0 := by
    unfold Y W at hy
    rw [hz,one_mul,div_eq_iff p.hl.ne'] at hy
    linarith
  rw [hx,hr,hz]; rfl

def highEnergy (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (caseD : p.m*p.C < p.D) (hi : p.n ≤ 4*p.m) : p.Energy where
  V := p.highV
  Δ := p.highD
  cv := by
    intro x r z h
    have hy := (p.hY h).ne'
    unfold lift3 highV ent U₃ Y W
    fun_prop (disch := exact hy)
  cd := by
    intro x r z h
    have hy := (p.hY h).ne'
    unfold lift3 highD U₃ dU₃ e dY force Y W H dz
    fun_prop (disch := exact hy)
  zero := by
    have he : p.Y 0 1 = 1 := by simp [Y,W,p.hl.ne']
    simp [highV,U₃,he,ent_zero]
  positive := p.highV_pos big hk
  deriv := p.highV_deriv
  strict := fun h _ => p.high_loss big hk caseD hi h

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 11. Tangent and kinetic estimates for M < h < k and 4m < n -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def δ (p : Coeff) := (1-p.M*p.ρ)/(p.M*p.l)
def j (p : Coeff) := -p.J
def B₀ (p : Coeff) := 1 - p.δ*p.D
def w (p : Coeff) (x : ℝ) := 1 + p.δ*x
def f (p : Coeff) (x : ℝ) := x*(1-x/p.L)/p.w x
def fp (p : Coeff) (x : ℝ) := (1-2*x/p.L-p.δ*x^2/p.L)/(p.w x)^2

theorem hδ (p : Coeff) (big : p.M < p.h) : 0 < p.δ := by
  refine div_pos (sub_pos.mpr ?_) (mul_pos p.hM p.hl)
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_left p.ρle p.hM.le)
  rw [← mul_div_assoc,mul_one,div_lt_one p.hh]
  exact big

theorem l_eq (p : Coeff) (hk : p.h < p.k) : p.l * p.h = p.M*p.h + p.n*(p.h-p.M) := by
  unfold l σ
  rw [p.finite_rate (hk.le.trans p.hka),← p.sum, ← p.prod]
  field_simp [p.hh.ne']
  ring

theorem delta_eq (p : Coeff) : p.δ*p.l*(p.l-p.n) = 1-p.l*p.ρ := by
  unfold δ
  field_simp [p.hM.ne', p.hl.ne']
  unfold l σ
  rw [← p.sum,← p.prod]
  ring

theorem w_bound (p : Coeff) (big : p.M < p.h) {x : ℝ} (hx : -p.a*p.b ≤ x) :
    p.M ≤ p.l*p.w x := by
  have he : p.l * p.w (-p.a*p.b) = p.M := by
    unfold w δ
    rw [neg_mul, ← p.prod]
    field_simp [p.hM.ne',p.hl.ne']
    unfold l σ
    rw [← p.sum,← p.prod]
    ring
  exact he.ge.trans (mul_le_mul_of_nonneg_left
    (add_le_add_right (mul_le_mul_of_nonneg_left hx (p.hδ big).le) _) p.hl.le)

theorem hw (p : Coeff) (big : p.M < p.h) {x : ℝ} (hx : -p.a*p.b ≤ x) : 0 < p.w x :=
  pos_of_mul_pos_right (p.hM.trans_le (p.w_bound big hx)) p.hl.le

theorem T_ab (p : Coeff) {r : ℝ} (hr : -p.n < r) : -p.a*p.b < p.T r := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have he : (p.T r + p.a*p.b)*p.H r = (r+p.a)*(r+p.b) := by
    unfold T
    rw [add_mul, div_mul_cancel₀ _ (p.hH hr').ne']
    unfold l H σ
    ring
  have e := mul_pos (show 0 < r+p.a by linarith [p.nle])
    (show 0 < r+p.b by linarith [p.nlb])
  rw [← he] at e
  linarith [pos_of_mul_pos_left e (p.hH hr').le]

theorem ll_bound (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k) :
    2*p.l ≤ 3*p.M := by
  apply le_of_mul_le_mul_right _ p.hh
  nlinarith only [p.l_eq hk, mul_le_mul_of_nonneg_right p.hnM (sub_nonneg.mpr big.le),
    mul_le_mul_of_nonneg_left (hk.le.trans p.k2M) p.hM.le]

theorem j_nonneg (p : Coeff) (hk : p.h < p.k) : 0 ≤ p.j := by
  unfold j J
  rw [p.finite_rate (hk.le.trans p.hka),← mul_div_assoc,mul_one]
  exact neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos p.hg
    (sub_nonpos.mpr ((one_le_div p.hh).mpr hk.le)))

theorem low_bounds (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (lo : 4*p.m < p.n) : 0 < p.B₀ ∧ 4*p.j ≤ p.B₀*p.l := by
  have ge : p.M^3 ≤ p.B₀*p.M*p.l*p.h := by
    have e : p.B₀*p.M*p.l*p.h = p.M^2*p.h-p.g*p.k*(p.h-p.M) := by
      unfold B₀ δ D
      rw [p.finite_rate (hk.le.trans p.hka),← p.prod]
      field_simp [p.hh.ne',p.hl.ne',p.hM.ne']
      nlinarith only [congrArg (fun t => p.M*t) (p.l_eq hk)]
    rw [e]
    have gk : p.g*p.k ≤ p.M^2 := by
      nlinarith only [mul_le_mul (show p.g ≤ p.M/2 by linarith [p.hgm,p.hnM,p.hm])
        p.k2M p.hk.le (half_pos p.hM).le]
    nlinarith only [mul_le_mul_of_nonneg_right gk (sub_nonneg.mpr big.le)]
  constructor
  · have := lt_of_lt_of_le (pow_pos p.hM 3) ge
    exact pos_of_mul_pos_left (pos_of_mul_pos_left (pos_of_mul_pos_left this p.hh.le)
      p.hl.le) p.hM.le
  · have hj : p.j*p.h = p.g*(p.k-p.h) := by
      unfold j J
      rw [p.finite_rate (hk.le.trans p.hka)]
      field_simp [p.hh.ne']
      ring
    have b : 4*p.j*p.h ≤ p.M^2 := by
      nlinarith only [hj,mul_le_mul (show 4*p.g ≤ p.M by linarith [p.hgm,p.hnM])
        (show p.k-p.h ≤ p.M by linarith [p.k2M]) (sub_nonneg.mpr hk.le) p.hM.le]
    apply le_of_mul_le_mul_right _ (mul_pos p.hh p.hM)
    nlinarith only [ge,mul_le_mul_of_nonneg_right b p.hM.le]

theorem tangent (p : Coeff) (big : p.M < p.h) {r x : ℝ}
    (hr : -p.n < r) (hx : -p.a*p.b < x) :
    p.f x - p.l*r - p.fp (p.T r)*(x-p.T r) ≤ 0 ∧
    (0 ≤ p.f x - p.l*r - p.fp (p.T r)*(x-p.T r) → r = 0) := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have ht := p.hw big (p.T_ab hr).le
  have hw := p.hw big hx.le
  have hL := p.hL
  have hd := p.hδ big
  have hH := p.hH hr'
  have he : p.f (p.T r) + p.fp (p.T r)*(x-p.T r) - p.f x =
      (1/p.L + p.δ)*(x-p.T r)^2 / (p.w (p.T r)^2*p.w x) := by
    unfold f fp
    field_simp [hL.ne',ht.ne',hw.ne']
    unfold w
    ring
  have h1 : p.f x ≤ p.f (p.T r)+p.fp (p.T r)*(x-p.T r) :=
    sub_nonneg.mp (he.symm ▸ (by positivity : 0 ≤ (1/p.L + p.δ)*(x-p.T r)^2 /
      (p.w (p.T r)^2*p.w x)))
  have he2 : p.w (p.T r)*p.H r^2*(p.l*r - p.f (p.T r)) =
      r^2*(p.H r*p.δ*p.l*(r+p.n)+(r+p.l)^2/p.L) := by
    unfold f
    field_simp [ht.ne',hL.ne']
    unfold w T
    field_simp [hH.ne']
    have hh : p.H r = 1 + r * p.ρ := rfl
    have e : p.H r - 1 + r*p.δ*p.l*(p.l-p.n)/p.l = r/p.l := by
      rw [hh]
      have h := p.delta_eq
      field_simp [p.hl.ne'] at h ⊢
      nlinarith only [congrArg (fun y => r*y) h]
    field_simp [p.hl.ne'] at e
    nlinarith only [congrArg (fun y => r*p.H r*p.L*y) e]
  have hrl := p.hrl hr'
  have hrn : 0 < r+p.n := by linarith
  have hl := p.hl
  have hb : 0 < p.H r*p.δ*p.l*(r+p.n)+(r+p.l)^2/p.L := by positivity
  have h2 : p.f (p.T r) ≤ p.l*r := by
    apply sub_nonneg.mp
    apply nonneg_of_mul_nonneg_right _ (mul_pos ht (sq_pos_of_pos hH))
    rw [he2]
    exact mul_nonneg (sq_nonneg r) hb.le
  refine ⟨by linarith, fun h => ?_⟩
  by_contra hn
  have h3 := mul_pos (sq_pos_of_ne_zero hn) hb
  rw [← he2] at h3
  linarith only [h1,h,pos_of_mul_pos_right h3 (mul_pos ht (sq_pos_of_pos hH)).le]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

theorem quadratic (a b c x y : ℝ) (ha : 0 < a) (hd : c^2 ≤ 4*a*b) :
    c*x*y ≤ a*x^2+b*y^2 := by
  apply le_of_mul_le_mul_left _ (show 0 < 4*a by positivity)
  nlinarith only [sq_nonneg (2*a*x-c*y), mul_le_mul_of_nonneg_right hd (sq_nonneg y)]

/-- Dimensioned kinetic correction, with u = r / (r + ℓ) and Z = (r + ℓ) / H. -/
def lowQ (p : Coeff) (x u Z : ℝ) :=
  -p.B₀*x^2 + p.j*Z*u*x + p.j*p.M*p.w x*u*(1-u/2)*x - p.j*p.M*p.w x*p.l*Z*u^2

theorem lowQpos (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (lo : 4*p.m < p.n) {x u Z : ℝ} (hz : p.M ≤ Z) (hz' : Z ≤ p.h)
    (hx : 0 ≤ x) (hu : 0 ≤ u) (hu' : u < 1) : p.lowQ x u Z ≤ 0 := by
  obtain ⟨hb,hj⟩ := p.low_bounds big hk lo
  have hp := p.j_nonneg hk
  have hm := p.hM
  have hl := p.hl
  have hd := p.hδ big
  have h1 : p.M*p.δ*p.l ≤ 1 := by
    have e : p.M*p.δ*p.l = 1-p.M*p.ρ := by
      unfold δ; field_simp [p.hM.ne',p.hl.ne']
    rw [e]; linarith [mul_nonneg p.hM.le p.hρ]
  have h2 : p.j*p.M*p.δ ≤ p.B₀/4 := by
    apply le_of_mul_le_mul_right _ hl
    nlinarith only [hj,mul_le_mul_of_nonneg_left h1 hp]
  have h3 : 3*p.j*p.M*x*u ≤ 3*p.B₀/4*x^2 + p.j*p.M^2*p.l*u^2 := by
    apply quadratic _ _ _ _ _ (by positivity)
    nlinarith only [mul_le_mul_of_nonneg_left hj (show 0 ≤ p.j*p.M^2 by positivity),
      sq_nonneg (p.j*p.M)]
  have he : p.j*p.M*p.w x*u*(1-u/2)*x ≤ p.j*p.M*u*x + p.B₀/4*x^2 := by
    unfold w
    have h4 : u*(1-u/2) ≤ 1 := by nlinarith
    nlinarith only [mul_le_mul_of_nonneg_right h2 (sq_nonneg x),
      mul_le_mul_of_nonneg_left h4 (show 0 ≤ p.j*p.M*p.δ*x^2 by positivity),
      show 0 ≤ p.j*p.M*u^2*x by positivity]
  have hw : 1 ≤ p.w x := by unfold w; linarith [mul_nonneg hd.le hx]
  have he2 : p.M ≤ p.w x*Z := by
    simpa using mul_le_mul hw hz hm.le (by linarith : 0 ≤ p.w x)
  unfold lowQ
  nlinarith only [he,h3,mul_le_mul_of_nonneg_left
    (hz'.trans (hk.le.trans p.k2M)) (show 0 ≤ p.j*u*x by positivity),
    mul_le_mul_of_nonneg_left he2 (show 0 ≤ p.j*p.M*p.l*u^2 by positivity)]

theorem lowQneg (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (lo : 4*p.m < p.n) {x u Z : ℝ} (hz : p.M ≤ Z) (hz' : Z ≤ p.h)
    (hx : -p.a*p.b < x) (hx' : x ≤ 0) : p.lowQ x u Z ≤ 0 := by
  obtain ⟨hb,hj⟩ := p.low_bounds big hk lo
  have hp := p.j_nonneg hk
  have hm := p.hM
  have hl := p.hl
  have hZ := hm.trans_le hz
  have hw := p.hw big hx.le
  have h1 : p.M*p.w x ≤ Z := by
    have e : p.w x ≤ 1 := by
      unfold w
      exact add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos (p.hδ big).le hx')
    exact (mul_le_of_le_one_right hm.le e).trans hz
  have h2 : Z ≤ 3*(p.M*p.w x) := by
    nlinarith only [hz'.trans (hk.le.trans p.k2M),p.w_bound big hx.le,
      mul_le_mul_of_nonneg_right (p.ll_bound big hk) hw.le]
  have h3 : (Z+p.M*p.w x)^2 ≤ 6*(p.M*p.w x*Z) := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr h2),
      sq_nonneg (p.M*p.w x)]
  have h4 : p.j*(Z+p.M*p.w x)*x*u ≤ p.B₀*x^2 + (p.j*p.M*p.w x*p.l*Z/2)*u^2 := by
    apply quadratic _ _ _ _ _ hb
    nlinarith only [mul_le_mul_of_nonneg_left h3 (sq_nonneg p.j),
      mul_le_mul_of_nonneg_left hj (show 0 ≤ p.j*p.M*p.w x*Z by positivity),
      show 0 ≤ p.j^2*p.M*p.w x*Z by positivity]
  have h5 : -x ≤ p.l*Z := by
    have e := mul_le_mul (p.hnM.trans (p.Ml big).le) hz hm.le p.hl.le
    rw [mul_comm p.n, p.prod] at e
    linarith
  unfold lowQ
  nlinarith only [h4,mul_le_mul_of_nonneg_left h5 (show 0 ≤ p.j*p.M*p.w x*u^2 by positivity)]

theorem lowQle (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (lo : 4*p.m < p.n) {x r : ℝ} (hr : -p.n < r) (hx : -p.a*p.b < x) :
    p.lowQ x (r/(r+p.l)) ((r+p.l)/p.H r) ≤ 0 := by
  have hr' : -p.b < r := by linarith [p.nlb]
  obtain ⟨hl,hu⟩ := p.Hbounds big hk hr.le
  have hZ := (le_div_iff₀ (p.hH hr')).2 hl
  have hZ' := (div_le_iff₀ (p.hH hr')).2 hu
  have hu' : r/(r+p.l) < 1 := by rw [div_lt_one (p.hrl hr')]; linarith [p.hl]
  rcases le_total x 0 with hn | hp
  · exact p.lowQneg big hk lo hZ hZ' hx hn
  rcases le_total 0 (r/(r+p.l)) with hs | hs
  · exact p.lowQpos big hk lo hZ hZ' hp hs hu'
  · have hb := (p.low_bounds big hk lo).1
    have hj := p.j_nonneg hk
    have hm := p.hM
    have hℓ := p.hl
    have hw := p.hw big hx.le
    have hZp := hm.trans_le hZ
    have hd : 0 ≤ 1-r/(r+p.l)/2 := by linarith
    unfold lowQ
    have h0 := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ p.j*((r+p.l)/p.H r) by positivity) hs
    have h1 := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ p.j*p.M*p.w x by positivity) hs
    exact sub_nonpos.mpr (le_trans (add_nonpos
      (add_nonpos (by exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hb.le) (sq_nonneg x))
        (mul_nonpos_of_nonpos_of_nonneg h0 hp))
      (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg h1 hd) hp)) (by positivity))

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def kin (p : Coeff) (r z : ℝ) := z*r^2/(r+p.l)
def dkin (p : Coeff) (x r z : ℝ) :=
  z*(r*(r+2*p.l)/(r+p.l)^2*p.H r*x-2*p.l*r^2/(r+p.l))

theorem dkin_eq (p : Coeff) {x r z : ℝ} (h : p.good x r z) :
    ((dz r z*r^2+z*(2*r*p.dr x r))*(r+p.l)-z*r^2*p.dr x r)/(r+p.l)^2 =
    p.dkin x r z := by
  unfold dkin dz dr
  field_simp [(p.hrl (good.rb p h)).ne']
  ring

def lowD (p : Coeff) (x r z : ℝ) :=
  (x/p.w x)*p.dx x r z + p.K*(p.D*(p.force r z*x)+p.j*p.M/2*p.dkin x r z)
    - p.m*p.L*(p.l*r+p.fp (p.T r)*(x-p.T r))

theorem lowD_eq (p : Coeff) (big : p.M < p.h) {x r z : ℝ} (h : p.good x r z) :
    p.lowD x r z = p.m*p.L*(p.f x-p.l*r-p.fp (p.T r)*(x-p.T r)) +
      p.K*z*p.H r/p.w x * p.lowQ x (r/(r+p.l)) ((r+p.l)/p.H r) := by
  have hr := good.rb p h
  have hw := p.hw big h.1.le
  have hH := p.hH hr
  have hrl := p.hrl hr
  have eq : p.H r*p.Q r = p.H r*p.D - p.j*r := by
    unfold Q j
    field_simp [hH.ne']
    ring
  have ex : p.dx x r z = p.m*(p.L-x)-p.K*z*(p.H r*x+p.H r*p.D-p.j*r) := by
    rw [p.dxQ x r z hr]
    nlinarith only [congrArg (fun y => p.K*z*y) eq]
  have e1 : x/p.w x*(p.m*(p.L-x)) = p.m*p.L*p.f x := by
    unfold f
    field_simp [hw.ne',p.hL.ne']
  have e2 : -(x/p.w x)*(p.K*z*(p.H r*x+p.H r*p.D-p.j*r))
      +p.K*(p.D*(p.force r z*x)+p.j*p.M/2*p.dkin x r z) =
      p.K*z*p.H r/p.w x * p.lowQ x (r/(r+p.l)) ((r+p.l)/p.H r) := by
    unfold force dkin lowQ B₀
    field_simp [hw.ne',hH.ne',hrl.ne']
    unfold w
    ring
  unfold lowD
  rw [ex,mul_sub,e1,← e2]
  ring

theorem low_loss (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (lo : 4*p.m < p.n) {x r z : ℝ} (h : p.good x r z)
    (ht : 0 ≤ p.lowD x r z) : r = 0 ∧ p.lowD x r z = 0 := by
  have e := p.lowD_eq big h
  have h₀ := p.tangent big h.2.1 h.1
  have h₁ := mul_nonpos_of_nonneg_of_nonpos (div_pos
    (mul_pos (mul_pos p.hK h.2.2) (p.hH (good.rb p h))) (p.hw big h.1.le)).le
    (p.lowQle big hk lo h.2.1 h.1)
  have h₂ := mul_pos p.hm p.hL
  have h₃ := mul_nonpos_of_nonneg_of_nonpos h₂.le h₀.1
  exact ⟨h₀.2 (nonneg_of_mul_nonneg_right (by linarith only [e,h₁,ht]) h₂),
    by linarith only [ht,e,h₁,h₃]⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 12. A variable logarithmic scale for h ≥ k -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def t (p : Coeff) (r : ℝ) := p.T r / p.Q r
def gap (p : Coeff) (r : ℝ) := p.l*r/p.D - p.t r/(1+p.t r)

theorem one_plus_div {x y : ℝ} (hy : 0 < y) (hx : -y < x) : 0 < 1+x/y := by
  linarith [(lt_div_iff₀ hy).mpr (show -1*y < x by linarith)]

theorem ht (p : Coeff) {r : ℝ} (hr : -p.n < r) : 0 < 1+p.t r := by
  have hr' : -p.b < r := by linarith [p.nlb]
  exact one_plus_div (p.hQ hr') (by linarith [p.T_ab hr,p.Qab hr'])

theorem hF (p : Coeff) {r : ℝ} (hr : -p.n < r) : 0 < p.F r := by
  have hr' : -p.b < r := by linarith [p.nlb]
  rw [← p.HQT hr']
  exact mul_pos (p.hH hr') (by linarith [p.T_ab hr,p.Qab hr'])

theorem ksub (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h) :
    p.k-p.l ≤ p.M-p.σ ∧ 2*(p.k-p.l) ≤ p.M := by
  have e : p.k-p.l ≤ p.σ := by unfold l; linarith [p.hka]
  suffices he : p.k-p.l ≤ p.M-p.σ from ⟨he,by linarith⟩
  rcases le_or_gt (2*p.σ) p.M with h | h
  · linarith
  have he : p.ρ = 1/p.h := by
    rcases p.rate with he | he
    · exact he
    · simp [σ,he.1] at h; linarith [p.hM]
  have hs : p.σ*p.h = p.M*p.n := by rw [σ,p.prod,he]; field_simp [p.hh.ne']
  have hl : p.l*p.h = p.M*p.h+p.n*(p.h-p.M) := by
    unfold l; rw [← p.sum]; linarith only [hs]
  have hh : p.h < 2*p.n := by
    apply lt_of_mul_lt_mul_left _ p.hM.le
    linarith [mul_lt_mul_of_pos_right h p.hh]
  apply le_of_mul_le_mul_right _ p.hh
  have e2 := mul_le_mul_of_nonneg_right
    (show p.h-p.M ≤ p.M by linarith [p.hnM]) (sub_nonneg.mpr (p.hnM.trans big.le))
  nlinarith only [hl,e2,hs,mul_le_mul_of_nonneg_right kh p.hh.le]

theorem scalar1 (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) {r : ℝ} (hr : -p.n < r) :
    0 < p.l*(p.C+r)-p.D := by
  have id : p.l*(p.C-p.n)-p.D = p.M*(p.M-p.σ)-p.g*(p.k-p.l) := by
    unfold C D l
    rw [← p.sum, ← p.prod]; ring
  have h1 := mul_le_mul_of_nonneg_left (p.ksub big kh).1 p.hg
  have h2 := mul_lt_mul_of_pos_right gs (show 0 < p.M-p.σ by linarith [p.σn big, p.hnM])
  nlinarith only [id,h1,h2,mul_lt_mul_of_pos_left hr p.hl]

theorem scalar2 (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) : 2*p.D ≤ p.l^2+2*p.l*(p.σ+p.g) := by
  have id : p.l^2+2*p.l*(p.σ+p.g)-2*p.D = p.M^2+p.n^2-p.σ^2-2*p.g*(p.k-p.l) := by
    unfold D l; rw [← p.sum, ← p.prod]; ring
  nlinarith only [id, mul_le_mul_of_nonneg_left (p.ksub big kh).2 p.hg,
    mul_le_mul_of_nonneg_right gs.le p.hM.le, mul_self_le_mul_self p.hσ (p.σn big).le]

theorem gap_eq (p : Coeff) {r : ℝ} (hr : -p.n < r) :
    p.gap r = r^2*(p.l*(p.C+r)-p.D)/(p.D*p.F r) := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have hq := p.hQ hr'
  have ht := p.ht hr
  have hf := p.hF hr
  have he : p.F r = p.Q r*(1+p.t r)*p.H r := by
    rw [← p.HQT hr', t]
    field_simp [hq.ne']
    ring
  have hi : p.t r/(1+p.t r) = r*(r+p.l)/p.F r := by
    rw [div_eq_div_iff ht.ne' hf.ne', he]
    unfold t T
    field_simp [hq.ne',(p.hH hr').ne']
  unfold gap
  rw [hi]
  field_simp [p.hD.ne',hf.ne']
  unfold F
  ring

theorem hgap (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) {r : ℝ} (hr : -p.n < r) :
    0 ≤ p.gap r ∧ (p.gap r ≤ 0 → r = 0) := by
  have h := p.scalar1 big kh gs hr
  have hf := p.hF hr
  have hd := p.hD
  rw [p.gap_eq hr]
  refine ⟨by positivity, fun e => ?_⟩
  by_contra hn
  exact (not_lt.mpr e) (div_pos (mul_pos (sq_pos_of_ne_zero hn) h) (mul_pos hd hf))

theorem tbound (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) {r : ℝ} (hr : 0 ≤ r) :
    p.t r ≤ p.l*r/p.D + (p.l*r/p.D)^2/2 := by
  have hr' : -p.b < r := by linarith [p.hb]
  have hq := p.hQ hr'
  have hH := p.hH hr'
  have hd := p.hD
  have hσ := add_nonneg p.hσ p.hg
  have he : p.H r*p.Q r = p.D + (p.σ+p.g)*r := by
    have e := p.HQQ hr'
    unfold D H at *
    unfold σ
    linarith only [e]
  have hi : p.t r * (p.D+(p.σ+p.g)*r) = r*(r+p.l) := by
    rw [← he]
    unfold t T
    field_simp [hH.ne',hq.ne']
  apply le_of_mul_le_mul_right _ (show 0 < p.D+(p.σ+p.g)*r by positivity)
  rw [hi]
  field_simp [hd]
  nlinarith only [mul_le_mul_of_nonneg_right (p.scalar2 big kh gs)
    (show 0 ≤ p.D*r^2 by positivity),
    show 0 ≤ p.l^2*(p.σ+p.g)*r^3 by positivity,
    p.scalar2 big kh gs,show 0 ≤ p.l^2*(p.σ+p.g)*r by positivity]

theorem Jbound (p : Coeff) (kh : p.k ≤ p.h) {r : ℝ} (hr : -p.n < r) :
    0 ≤ p.J/p.H r ∧ p.J/p.H r ≤ p.m := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have hH := p.hH hr'
  constructor
  · have hh : p.k*p.ρ ≤ 1 := by
      exact (mul_le_mul_of_nonneg_left p.ρle p.hk.le).trans (by
        rw [← mul_div_assoc,mul_one,div_le_one p.hh]; exact kh)
    exact div_nonneg (mul_nonneg p.hg (sub_nonneg.mpr hh)) hH.le
  · refine le_trans ?_ p.hgm
    rw [div_le_iff₀ hH]
    unfold J H
    apply mul_le_mul_of_nonneg_left _ p.hg
    nlinarith only [mul_le_mul_of_nonneg_right (show -p.k ≤ r by linarith [p.hbk]) p.hρ]

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def loss (m L Q j A x t k : ℝ) :=
  m*L*(A + (x-t)^2/((1+x)*(1+t)^2)) + m*Q*(x^2/(1+x)) - j*Q*(t-x)*k

theorem scalarLoss {m L Q j A x t k : ℝ} (hm : 0 < m) (hL : 0 < L)
    (hQ : 0 < Q) (hj : 0 ≤ j) (jm : j ≤ m) (ha : 0 ≤ A)
    (hx : 0 < 1+x) (ht : 0 < 1+t) (hT : Q*t ≤ L)
    (hk : 0 ≤ k) (kb : k ≤ x^2/(1+x)) (kA : 0 ≤ x → x < t → k ≤ A) :
    0 ≤ loss m L Q j A x t k ∧ (loss m L Q j A x t k ≤ 0 → A ≤ 0) := by
  let c := (x-t)^2/((1+x)*(1+t)^2)
  let d := x^2/(1+x)
  have hc : 0 ≤ c := by unfold c; positivity
  have hd : 0 ≤ d := by unfold d; positivity
  have hd' : 0 ≤ m*Q*d := by positivity
  have hc' : 0 ≤ m*L*c := by positivity
  have hpos : 0 < m*L := mul_pos hm hL
  have hsplit : loss m L Q j A x t k = m*L*A + (m*L*c+m*Q*d-j*Q*(t-x)*k) := by
    unfold loss c d; ring
  have enough : j*Q*(t-x)*k ≤ m*L*c+m*Q*d →
      0 ≤ loss m L Q j A x t k ∧ (loss m L Q j A x t k ≤ 0 → A ≤ 0) := by
    intro h
    rw [hsplit]
    exact ⟨add_nonneg (mul_nonneg hpos.le ha) (sub_nonneg.mpr h),fun he =>
      nonpos_of_mul_nonpos_right (le_trans (le_add_of_nonneg_right (sub_nonneg.mpr h)) he) hpos⟩
  rcases le_or_gt t x with h | h
  · apply enough
    exact le_trans (mul_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hj hQ.le) (sub_nonpos.mpr h)) hk)
        (add_nonneg hc' hd')
  have htx := sub_pos.mpr h
  have he : j*Q*(t-x)*k ≤ m*Q*(t-x)*d :=
    mul_le_mul (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right jm hQ.le) htx.le)
      kb hk (by positivity)
  rcases le_or_gt t 0 with ht0 | ht0
  · apply enough
    have e : t-x ≤ 1 := by linarith
    nlinarith only [he,hc',mul_le_mul_of_nonneg_left e hd']
  rcases le_or_gt 0 x with hx0 | hx0
  · have h1 : j*Q*(t-x)*k ≤ m*L*A := by
      have hh : Q*(t-x) ≤ L := by linarith [mul_nonneg hQ.le hx0]
      rw [mul_assoc j]
      exact mul_le_mul (mul_le_mul jm hh (by positivity) hm.le) (kA hx0 h) hk hpos.le
    have h2 : 0 < m*L*c := by
      exact mul_pos hpos (div_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr h.ne))
        (mul_pos hx (sq_pos_of_pos ht)))
    have hh : 0 < loss m L Q j A x t k := by rw [hsplit]; linarith
    exact ⟨hh.le, fun hn => False.elim ((not_lt.mpr hn) hh)⟩
  · apply enough
    have hh : d ≤ c := by
      unfold d c
      rw [div_le_div_iff₀ hx (mul_pos hx (sq_pos_of_pos ht))]
      have h1 : (-x)*(1+t) ≤ t-x := by nlinarith [mul_nonneg ht0.le hx.le]
      have h2 := mul_self_le_mul_self (mul_nonneg (neg_nonneg.mpr hx0.le) ht.le) h1
      nlinarith only [mul_le_mul_of_nonneg_left h2 hx.le]
    have h1 := mul_le_mul (mul_le_mul_of_nonneg_left hT hm.le) hh hd hpos.le
    nlinarith only [he,h1,mul_le_mul_of_nonneg_left (show t-x ≤ 1+t by linarith) hd']

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

def u (p : Coeff) (x r : ℝ) := x/p.Q r
def scaleD (p : Coeff) (x r z k : ℝ) :=
  p.u x r/(1+p.u x r)*p.dx x r z -
  p.J/(p.H r)^2*k*p.dr x r + p.K*(p.force r z*x) -
  p.m*p.L*(p.l/p.D*r+(p.u x r-p.t r)/(1+p.t r)^2)

theorem hu (p : Coeff) {x r z : ℝ} (h : p.good x r z) : 0 < 1+p.u x r :=
  one_plus_div (p.hQ (good.rb p h)) (by linarith [p.Qab (good.rb p h),h.1])

theorem scale_eq (p : Coeff) {x r z : ℝ} (h : p.good x r z) (k : ℝ) :
    -p.scaleD x r z k =
      loss p.m p.L (p.Q r) (p.J/p.H r) (p.gap r) (p.u x r) (p.t r) k := by
  have hr := good.rb p h
  have hu := p.hu h
  have ht := p.ht h.2.1
  have hq := p.hQ hr
  have hH := p.hH hr
  have h1 : p.u x r*p.Q r = x := div_mul_cancel₀ _ hq.ne'
  have h2 : p.t r*p.Q r = p.T r := div_mul_cancel₀ _ hq.ne'
  have he : p.u x r/(1+p.u x r)*p.dx x r z + p.K*(p.force r z*x) =
      p.m*p.L*(p.u x r/(1+p.u x r)) - p.m*p.Q r*((p.u x r)^2/(1+p.u x r)) := by
    rw [p.dxQ x r z hr]
    unfold force
    field_simp [hu.ne']
    generalize p.u x r = X at h1 ⊢
    rw [← h1]
    ring
  have hi : p.J/(p.H r)^2*k*p.dr x r =
      -(p.J/p.H r)*(p.Q r)*(p.t r-p.u x r)*k := by
    rw [p.drT x r hr,← h2]
    generalize p.u x r = X at h1 ⊢
    rw [← h1]
    field_simp [hH.ne']
    ring
  have id (a t : ℝ) (ha : 0 < 1+a) (ht : 0 < 1+t) :
      a/(1+a)-t/(1+t)-(a-t)/(1+t)^2 = -(a-t)^2/((1+a)*(1+t)^2) := by
    field_simp [ha.ne',ht.ne']
    ring
  unfold scaleD loss gap
  have hi2 := id _ _ hu ht
  rw [neg_div] at hi2
  rw [hi,show p.l/p.D*r = p.l*r/p.D by ring]
  linarith only [he,congrArg (fun y => p.m*p.L*y) hi2]

theorem scale_loss (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) {x r z k : ℝ} (h : p.good x r z) (hT : p.T r ≤ p.L)
    (hk : 0 ≤ k) (kb : k ≤ (p.u x r)^2/(1+p.u x r))
    (kA : 0 ≤ p.u x r → p.u x r < p.t r → k ≤ p.gap r)
    (hd : 0 ≤ p.scaleD x r z k) : r = 0 ∧ p.scaleD x r z k = 0 := by
  have hq := p.hQ (good.rb p h)
  have he : p.Q r*p.t r ≤ p.L := by rw [t,mul_div_cancel₀ _ hq.ne']; exact hT
  have hJ := p.Jbound kh h.2.1
  have hgap := p.hgap big kh gs h.2.1
  have hl := scalarLoss p.hm p.hL hq hJ.1 hJ.2 hgap.1 (p.hu h) (p.ht h.2.1) he hk kb kA
  rw [← p.scale_eq h k] at hl
  exact ⟨hgap.2 (hl.2 (neg_nonpos.mpr hd)), le_antisymm (neg_nonneg.mp hl.1) hd⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Set Real

def gapLog (x : ℝ) := log (1+x)-x/(1+x)

theorem gapLog_bounds {x : ℝ} (hx : 0 < 1+x) :
    0 ≤ gapLog x ∧ gapLog x ≤ x^2/(1+x) := by
  have he : gapLog x = ent (1+x)⁻¹ := by
    unfold gapLog ent
    rw [log_inv]
    field_simp [hx.ne']
    ring
  refine ⟨he.symm ▸ ent_nonneg (inv_pos.mpr hx),?_⟩
  have h := log_le_sub_one_of_pos hx
  have hi : x^2/(1+x) = x-x/(1+x) := by field_simp [hx.ne']; ring
  unfold gapLog
  rw [hi]
  linarith

theorem gapLog_mono {x t : ℝ} (hx : 0 ≤ x) (h : x < t) : gapLog x ≤ gapLog t := by
  have hd (s : ℝ) (hs : x ≤ s) : HasDerivAt gapLog (s/(1+s)^2) s := by
    have hh : 0 < 1+s := by linarith
    have hi : HasDerivAt (fun u : ℝ => 1+u) 1 s := (hasDerivAt_id s).const_add 1
    apply ((hi.log hh.ne').sub ((hasDerivAt_id s).div hi hh.ne')).congr_deriv
    simp only [id_eq]
    field_simp [hh.ne']
    ring
  obtain ⟨s,hs,he⟩ := mean (f := gapLog) (d := fun u => u/(1+u)^2) h
    (fun s hs => (hd s hs.1).continuousAt.continuousWithinAt)
    (fun s hs => hd s hs.1.le)
  exact sub_nonneg.mp (he ▸ mul_nonneg (div_nonneg (hx.trans hs.1.le) (sq_nonneg _))
    (sub_nonneg.mpr h.le))

theorem exp_bound {y : ℝ} (hy : 0 ≤ y) : 1+y+y^2/2 ≤ exp y := by
  let f := fun u : ℝ => 1+u+u^2/2-exp u
  have hd (u : ℝ) : HasDerivAt f (1+u-exp u) u := by
    apply ((((hasDerivAt_id u).const_add 1).add ((squareD (hasDerivAt_id u)).div_const 2)).sub
      (hasDerivAt_exp u)).congr_deriv
    simp only [id_eq]
    ring
  have he := decreasing (f := f) (d := fun u => 1+u-exp u) hy
    (by unfold f; fun_prop) (fun u _ => hd u) (fun u _ => by linarith [add_one_le_exp u])
  have h0 : f 0 = 0 := by simp [f]
  rw [h0] at he
  exact sub_nonpos.mp he

theorem gapLog_le_gap (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) {r x z : ℝ} (h : p.good x r z) (hu : 0 ≤ p.u x r)
    (hut : p.u x r < p.t r) : gapLog (p.u x r) ≤ p.gap r := by
  have hr := good.rb p h
  have hrp : 0 ≤ r := by
    have ht := hu.trans_lt hut
    unfold t T at ht
    rw [lt_div_iff₀ (p.hQ hr),zero_mul,lt_div_iff₀ (p.hH hr),zero_mul] at ht
    exact (pos_of_mul_pos_left ht (p.hrl hr).le).le
  have he := exp_bound (div_nonneg (mul_nonneg p.hl.le hrp) p.hD.le)
  have he' : log (1+p.t r) ≤ p.l*r/p.D :=
    (log_le_iff_le_exp (p.ht h.2.1)).mpr (by linarith only [he,p.tbound big kh gs hrp])
  exact (gapLog_mono hu hut).trans (sub_le_sub he' (le_refl _))

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 13. Integral corrections and positive definiteness -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Set Real

/-- A primitive on the interval r > −n, normalized at zero. -/
structure Primitive (p : Coeff) (d : ℝ → ℝ) where
  G : ℝ → ℝ
  zero : G 0 = 0
  deriv : ∀ {r : ℝ}, -p.n < r → HasDerivAt G (d r) r

theorem hratio (p : Coeff) {r : ℝ} (hr : -p.n < r) : 0 < 1+r/p.l :=
  one_plus_div p.hl (by linarith [p.bl,p.nlb])

theorem kinetic_gap {p : Coeff} {d : ℝ → ℝ} (P : p.Primitive d)
    (a : ℝ) (hd : ∀ r : ℝ, -p.n < r → r ≠ 0 → 0 < r*(a/(r+p.l)-d r))
    {r : ℝ} (hr : -p.n < r) :
    0 ≤ a*log (1+r/p.l)-P.G r ∧ (a*log (1+r/p.l)-P.G r ≤ 0 → r = 0) := by
  let f := fun t => a*log (1+t/p.l)-P.G t
  let g := fun t => a/(t+p.l)-d t
  have der (t : ℝ) (ht : -p.n < t) : HasDerivAt f (g t) t := by
    have h1 : HasDerivAt (fun s : ℝ => 1+s/p.l) (1/p.l) t :=
      ((hasDerivAt_id t).div_const p.l).const_add 1
    apply (((h1.log (p.hratio ht).ne').const_mul a).sub (P.deriv ht)).congr_deriv
    have he : 1+t/p.l = (t+p.l)/p.l := by field_simp [p.hl.ne']; ring
    rw [he]
    unfold g
    field_simp [p.hl.ne',(p.hrl (by linarith [p.nlb] : -p.b < t)).ne']
  have f0 : f 0 = 0 := by simp [f,P.zero]
  have h0 : -p.n < 0 := by linarith [p.hn]
  change 0 ≤ f r ∧ (f r ≤ 0 → r = 0)
  rcases eq_or_ne r 0 with he | he
  · subst r; simp [f0]
  have hpos : 0 < f r := by
    rcases lt_or_gt_of_ne he with h | h
    · obtain ⟨s,hs,e⟩ := mean (f := f) (d := g) h
        (fun t ht => (der t (hr.trans_le ht.1)).continuousAt.continuousWithinAt)
        (fun t ht => der t (hr.trans ht.1))
      have hs' : g s < 0 := neg_of_mul_pos_right (hd s (hr.trans hs.1) hs.2.ne) hs.2.le
      linarith only [e,f0,mul_neg_of_neg_of_pos hs' (sub_pos.mpr h)]
    · obtain ⟨s,hs,e⟩ := mean (f := f) (d := g) h
        (fun t ht => (der t (h0.trans_le ht.1)).continuousAt.continuousWithinAt)
        (fun t ht => der t (h0.trans ht.1))
      have hs' : 0 < g s := pos_of_mul_pos_right (hd s (h0.trans hs.1) hs.1.ne') hs.1.le
      linarith only [e,f0,mul_pos hs' (sub_pos.mpr h)]
  exact ⟨hpos.le,fun h => False.elim ((not_lt.mpr h) hpos)⟩

theorem shift_log (p : Coeff) {x r z : ℝ} (h : p.good x r z) (a g : ℝ) :
    (a/p.l)*(p.W r z-p.l)-(a*log z+g) =
    a*ent (p.Y r z)+(a*log (1+r/p.l)-g) := by
  have he : p.Y r z = z*(1+r/p.l) := by unfold Y W; field_simp [p.hl.ne']; ring
  unfold ent
  rw [he,log_mul h.2.2.ne' (p.hratio h.2.1).ne']
  unfold W
  field_simp [p.hl.ne']
  ring

theorem shape_pos {p : Coeff} {d : ℝ → ℝ} (P : p.Primitive d) (a : ℝ) (ha : 0 < a)
    (hd : ∀ r : ℝ, -p.n < r → r ≠ 0 → 0 < r*(a/(r+p.l)-d r))
    {x r z : ℝ} (h : p.good x r z) :
    0 ≤ (a/p.l)*(p.W r z-p.l)-(a*log z+P.G r) ∧
    ((a/p.l)*(p.W r z-p.l)-(a*log z+P.G r) ≤ 0 → r = 0 ∧ z = 1) := by
  rw [p.shift_log h]
  obtain ⟨h0,h1⟩ := kinetic_gap P a hd h.2.1
  have hp := p.hY h
  have hn := mul_nonneg ha.le (ent_nonneg hp)
  refine ⟨add_nonneg hn h0,fun he => ?_⟩
  have hr := h1 (by linarith)
  have hz := ent_mul_zero ha hp (by linarith)
  rw [hr] at hz
  simp only [Y,W,zero_add,mul_div_cancel_right₀ _ p.hl.ne'] at hz
  exact ⟨hr,hz⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Set Real

def lowG (p : Coeff) (r : ℝ) := p.fp (p.T r)/p.H r

theorem lowG_cont (p : Coeff) (big : p.M < p.h) (r : ℝ) (hr : -p.n < r) :
    ContinuousAt p.lowG r := by
  have hh := (p.hH (by linarith [p.nlb] : -p.b < r)).ne'
  have hw := (p.hw big (p.T_ab hr).le).ne'
  unfold lowG fp w T H
  fun_prop (disch := first | exact hh | exact pow_ne_zero 2 hw)

theorem lowG_sign (p : Coeff) (big : p.M < p.h) (r : ℝ) (hr : -p.n < r) (hn : r ≠ 0) :
    0 < r*(p.l/(r+p.l)-p.lowG r) := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have h1 := (p.tangent big hr (x := 0) (by linarith [mul_pos p.ha p.hb])).2
  have h2 : p.f 0 - p.l*r - p.fp (p.T r)*(0-p.T r) < 0 :=
    lt_of_not_ge (fun h => hn (h1 h))
  have he : r*(p.l/(r+p.l)-p.lowG r)*(r+p.l) = p.l*r-p.fp (p.T r)*p.T r := by
    unfold lowG
    generalize p.fp (p.T r) = a
    unfold T
    field_simp [(p.hrl hr').ne',(p.hH hr').ne']
  have hf : p.f 0 = 0 := by simp [f]
  exact pos_of_mul_pos_left (by linarith only [he,h2,hf]) (p.hrl hr').le

def lowV (p : Coeff) (P : p.Primitive p.lowG) (x r z : ℝ) :=
  ent (p.w x)/p.δ^2 + p.K*(p.D*(p.W r z-p.l)+p.j*p.M/2*p.kin r z) -
  p.m*p.L*(p.l*log z+P.G r)

theorem lowV_pos (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k)
    (P : p.Primitive p.lowG) {x r z : ℝ} (h : p.good x r z) (hp : p.lowV P x r z ≤ 0) :
    (x,r,z) = star := by
  obtain ⟨h0,h1⟩ := shape_pos P p.l p.hl (p.lowG_sign big) h
  rw [div_self p.hl.ne',one_mul] at h0 h1
  have h2 := mul_nonneg (mul_pos p.hm p.hL).le h0
  have h3 := p.hw big h.1.le
  have hd := p.hδ big
  have h4 := div_nonneg (ent_nonneg h3) (sq_nonneg p.δ)
  have h5 : 0 ≤ p.K*(p.j*p.M/2*p.kin r z) :=
    mul_nonneg p.hK.le (mul_nonneg (div_nonneg (mul_nonneg (p.j_nonneg hk) p.hM.le) (by norm_num))
      (div_nonneg (mul_nonneg h.2.2.le (sq_nonneg r)) (p.hrl (good.rb p h)).le))
  unfold lowV at hp
  rw [mul_add p.K,← mul_assoc p.K p.D,p.KD] at hp
  have he : ent (p.w x)/p.δ^2 ≤ 0 := by linarith only [hp,h2,h5]
  rw [div_le_iff₀ (sq_pos_of_pos hd),zero_mul] at he
  have hx : x = 0 := by simpa [w,hd.ne'] using ent_eq h3 he
  obtain ⟨hr,hz⟩ := h1 (nonpos_of_mul_nonpos_right
    (by linarith only [hp,h4,h5]) (mul_pos p.hm p.hL))
  rw [hx,hr,hz]; rfl

theorem Step.kinD {p : Coeff} {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t)
    (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.kin (R u) (Z u)) (p.dkin (X t) (R t) (Z t)) t := by
  apply ((s.z.mul (squareD s.r)).div (s.r.add_const p.l) (p.hrl (good.rb p h)).ne').congr_deriv
  exact p.dkin_eq h

theorem lowV_deriv (p : Coeff) (big : p.M < p.h) (P : p.Primitive p.lowG)
    {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.lowV P (X u) (R u) (Z u)) (p.lowD (X t) (R t) (Z t)) t := by
  have hr := good.rb p h
  have hw := p.hw big h.1.le
  have e1 : HasDerivAt (fun u => ent (p.w (X u))/p.δ^2)
      (X t/p.w (X t)*p.dx (X t) (R t) (Z t)) t := by
    apply ((ent_deriv ((s.x.const_mul p.δ).const_add 1) hw).div_const (p.δ^2)).congr_deriv
    unfold w at hw ⊢
    field_simp [hw.ne',(p.hδ big).ne']
    ring
  have e2 : HasDerivAt (fun u => P.G (R u)) (p.fp (p.T (R t))*(X t-p.T (R t))) t := by
    apply ((P.deriv h.2.1).comp t s.r).congr_deriv
    unfold lowG
    rw [p.drT _ _ hr]
    field_simp [(p.hH hr).ne']
  have e3 : HasDerivAt (fun u => log (Z u)) (R t) t := by
    apply (s.z.log h.2.2.ne').congr_deriv
    exact mul_div_cancel_right₀ _ h.2.2.ne'
  exact (e1.add ((((s.WD.sub_const p.l).const_mul p.D).add
    ((s.kinD h).const_mul (p.j*p.M/2))).const_mul p.K)).sub
    (((e3.const_mul p.l).add e2).const_mul (p.m*p.L))

def lowEnergy (p : Coeff) (big : p.M < p.h) (hk : p.h < p.k) (lo : 4*p.m < p.n)
    (P : p.Primitive p.lowG) : p.Energy where
  V := p.lowV P
  Δ := p.lowD
  cv := by
    intro x r z h
    have hg : ContinuousAt (fun s : State => P.G s.2.1) (x,r,z) :=
      (P.deriv h.2.1).continuousAt.comp (f := fun s : State => s.2.1) (by fun_prop)
    have hw := (p.hw big h.1.le).ne'
    have hz := h.2.2.ne'
    have hr := (p.hrl (good.rb p h)).ne'
    unfold lift3 lowV W kin ent w
    fun_prop (disch := first | exact hw | exact hz | exact hr)
  cd := by
    intro x r z h
    have hw := (p.hw big h.1.le).ne'
    have hT := (p.hw big (p.T_ab h.2.1).le).ne'
    have hH := (p.hH (good.rb p h)).ne'
    have hr := (p.hrl (good.rb p h)).ne'
    unfold lift3 lowD dkin dx force fp T w H
    fun_prop (disch := first | exact hw | exact hr | exact pow_ne_zero 2 hr | exact hH | exact pow_ne_zero 2 hT)
  zero := by simp [lowV,kin,W,w,ent_zero,P.zero]
  positive := p.lowV_pos big hk P
  deriv := p.lowV_deriv big P
  strict := fun h _ => p.low_loss big hk lo h

end Bio.sairs_global_stability_conjecture.Coeff
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

open Set Real

def scaleG (p : Coeff) (r : ℝ) :=
  1/((1+p.t r)^2*p.Q r*p.H r)

theorem scaleG_cont (p : Coeff) (r : ℝ) (hr : -p.n < r) : ContinuousAt p.scaleG r := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have hh := p.hH hr'
  have hq := p.hQ hr'
  have ht := p.ht hr
  have ha := mul_pos (mul_pos (sq_pos_of_pos ht) hq) hh
  unfold scaleG t T Q H
  fun_prop (disch := first | exact hh.ne' | exact hq.ne' | exact ha.ne')

theorem scaleG_sign (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h)
    (gs : p.g < p.M) (r : ℝ) (hr : -p.n < r) (hn : r ≠ 0) :
    0 < r*((p.l/p.D)/(r+p.l)-p.scaleG r) := by
  have hr' : -p.b < r := by linarith [p.nlb]
  have ht := p.ht hr
  have he : r*((p.l/p.D)/(r+p.l)-p.scaleG r)*(r+p.l) =
      p.gap r+(p.t r)^2/(1+p.t r)^2 := by
    have e : r*(r+p.l) = p.t r*p.Q r*p.H r := by
      unfold t T
      field_simp [(p.hH hr').ne',(p.hQ hr').ne']
    unfold gap scaleG
    field_simp [p.hD.ne',ht.ne',(p.hrl hr').ne',(p.hQ hr').ne',(p.hH hr').ne']
    nlinarith only [congrArg (fun y => p.D*y) e]
  have hpos : 0 < p.gap r := lt_of_not_ge (fun e => hn ((p.hgap big kh gs hr).2 e))
  exact pos_of_mul_pos_left (he.symm ▸ add_pos_of_pos_of_nonneg hpos (by positivity :
    0 ≤ (p.t r)^2/(1+p.t r)^2)) (p.hrl hr').le

def scaleV (p : Coeff) (P : p.Primitive p.scaleG) (x r z : ℝ) :=
  p.Q r*ent (1+p.u x r) + p.K*(p.W r z-p.l) -
    p.m*p.L*(p.l/p.D*log z+P.G r)

theorem scaleV_pos (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h) (gs : p.g < p.M)
    (P : p.Primitive p.scaleG) {x r z : ℝ} (h : p.good x r z) (hp : p.scaleV P x r z ≤ 0) :
    (x,r,z) = star := by
  have hq := p.hQ (good.rb p h)
  obtain ⟨h0,h1⟩ := shape_pos P _ (div_pos p.hl p.hD) (p.scaleG_sign big kh gs) h
  have h2 := mul_nonneg (mul_pos p.hm p.hL).le h0
  have h3 := mul_nonneg hq.le (ent_nonneg (p.hu h))
  have he : p.m*p.L*((p.l/p.D)/p.l) = p.K := by
    unfold K; field_simp [p.hl.ne',p.hD.ne']
  have hh := congrArg (fun u => u*(p.W r z-p.l)) he
  unfold scaleV at hp
  have hx : x = 0 := by
    have hh' := ent_mul_zero hq (p.hu h) (by linarith only [h2,hh,hp])
    simpa [u,hq.ne'] using hh'
  obtain ⟨hr,hz⟩ := h1 (nonpos_of_mul_nonpos_right
    (by linarith only [h3,hh,hp]) (mul_pos p.hm p.hL))
  rw [hx,hr,hz]; rfl

theorem varying_entropy {x q : ℝ → ℝ} {a b t : ℝ} (hx : HasDerivAt x a t)
    (hq : HasDerivAt q b t) (h0 : 0 < q t) (h1 : 0 < 1+x t/q t) :
    HasDerivAt (fun s => q s*ent (1+x s/q s))
      ((x t/q t)/(1+x t/q t)*a-gapLog (x t/q t)*b) t := by
  apply (hq.mul (ent_deriv ((hx.div hq h0.ne').const_add 1) h1)).congr_deriv
  simp only [Pi.div_apply]
  unfold ent gapLog
  have h2 : 0 < q t+x t := by
    have hh := mul_pos h0 h1
    rw [mul_add,mul_one,mul_div_cancel₀ _ h0.ne'] at hh
    exact hh
  field_simp [h0.ne',h1.ne',h2.ne']
  ring

theorem scaleV_deriv (p : Coeff) (P : p.Primitive p.scaleG)
    {X R Z : ℝ → ℝ} {t : ℝ} (s : p.Step X R Z t) (h : p.good (X t) (R t) (Z t)) :
    HasDerivAt (fun u => p.scaleV P (X u) (R u) (Z u))
      (p.scaleD (X t) (R t) (Z t) (gapLog (p.u (X t) (R t)))) t := by
  have hr := good.rb p h
  have hq := p.hQ hr
  have ht := p.ht h.2.1
  have hH := p.hH hr
  have e1 := varying_entropy s.x (s.QD hr) hq (p.hu h)
  have e2 : HasDerivAt (fun u => P.G (R u))
      ((p.u (X t) (R t)-p.t (R t))/(1+p.t (R t))^2) t := by
    apply ((P.deriv h.2.1).comp t s.r).congr_deriv
    unfold scaleG
    rw [p.drT _ _ hr]
    field_simp [hq.ne',ht.ne',hH.ne']
    unfold u Coeff.t
    field_simp [hq.ne']
  have e3 : HasDerivAt (fun u => log (Z u)) (R t) t := by
    apply (s.z.log h.2.2.ne').congr_deriv
    exact mul_div_cancel_right₀ _ h.2.2.ne'
  apply ((e1.add ((s.WD.sub_const p.l).const_mul p.K)).sub
    (((e3.const_mul (p.l/p.D)).add e2).const_mul (p.m*p.L))).congr_deriv
  unfold scaleD u; ring

def scaleEnergy (p : Coeff) (big : p.M < p.h) (kh : p.k ≤ p.h) (gs : p.g < p.M)
    (P : p.Primitive p.scaleG) : p.Energy where
  V := p.scaleV P
  Δ := fun x r z => p.scaleD x r z (gapLog (p.u x r))
  cv := by
    intro x r z h
    have hg : ContinuousAt (fun s : State => P.G s.2.1) (x,r,z) :=
      (P.deriv h.2.1).continuousAt.comp (f := fun s : State => s.2.1) (by fun_prop)
    have hq := (p.hQ (good.rb p h)).ne'
    have hh := (p.hH (good.rb p h)).ne'
    have hu := (p.hu h).ne'
    have hz := h.2.2.ne'
    unfold lift3 scaleV ent W u Q H
    fun_prop (disch := first | exact hh | exact hq | exact hu | exact hz)
  cd := by
    intro x r z h
    have hq := (p.hQ (good.rb p h)).ne'
    have hh := (p.hH (good.rb p h)).ne'
    have hu := (p.hu h).ne'
    have ht := (p.ht h.2.1).ne'
    unfold lift3 scaleD gapLog u Coeff.t dr dx force T Q H
    fun_prop (disch := first | exact hh | exact hq | exact hu | exact pow_ne_zero 2 ht | exact pow_ne_zero 2 hh)
  zero := by simp [scaleV,W,u,P.zero,ent_zero]
  positive := p.scaleV_pos big kh gs P
  deriv := p.scaleV_deriv P
  strict := by
    intro x r z h hT
    have he := gapLog_bounds (p.hu h)
    exact p.scale_loss big kh gs h hT he.1 he.2 (p.gapLog_le_gap big kh gs h)

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 14. The exhaustive parameter split -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
set_option maxHeartbeats 2000000

/-- The parameter splits cover all rates. The last two cases use a primitive of
a continuous real function on the half-line r > −n. -/
theorem exists_energy (p : Coeff)
    (integrate : ∀ d : ℝ → ℝ, (∀ r : ℝ, -p.n < r → ContinuousAt d r) →
      Nonempty (p.Primitive d)) : Nonempty p.Energy := by
  rcases le_or_gt p.h p.M with h | h
  · by_cases hd : p.d₁ = 0
    · exact ⟨p.specialEnergy h hd⟩
    · exact ⟨p.filterEnergy h hd⟩
  have big : p.M < p.h := h
  rcases le_or_gt p.D (p.m*p.C) with hD | hD
  · exact ⟨p.kineticEnergy big hD⟩
  rcases le_or_gt p.k p.h with hk | hk
  · obtain ⟨P⟩ := integrate p.scaleG p.scaleG_cont
    exact ⟨p.scaleEnergy big hk (p.gsmall hD) P⟩
  rcases le_or_gt p.n (4*p.m) with hi | lo
  · exact ⟨p.highEnergy big hk hD hi⟩
  · obtain ⟨P⟩ := integrate p.lowG (p.lowG_cont big)
    exact ⟨p.lowEnergy big hk lo P⟩

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 15. Construction of primitives -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Coeff
open Set MeasureTheory

/-- The first fundamental theorem of calculus on the open growth interval. -/
theorem integrate (p : Coeff) (d : ℝ → ℝ)
    (hd : ∀ r : ℝ, -p.n < r → ContinuousAt d r) : Nonempty (p.Primitive d) := by
  refine ⟨⟨fun r => ∫ s in (0 : ℝ)..r, d s, by simp, ?_⟩⟩
  intro r hr
  have hc : ContinuousOn d (Ioi (-p.n)) := fun x hx => (hd x hx).continuousWithinAt
  have hi : ContinuousOn d (uIcc 0 r) := by
    apply hc.mono
    intro x hx
    have e : min 0 r ≤ x := hx.1
    exact lt_of_lt_of_le (lt_min (by linarith [p.hn]) hr) e
  exact intervalIntegral.integral_hasDerivAt_right hi.intervalIntegrable
    (hc.stronglyMeasurableAtFilter isOpen_Ioi r hr) (hd r hr)

end Bio.sairs_global_stability_conjecture.Coeff
end

/-! ## 16. Existence, invariance of the simplex and uniqueness -/

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Rates
set_option maxHeartbeats 2000000

open Set Filter Topology
open scoped NNReal

def unitClip (x : ℝ) := max 0 (min 1 x)
def clampPop (y : Population) : Population :=
  (unitClip y.1,unitClip y.2.1,unitClip y.2.2.1,unitClip y.2.2.2)
def boundedField (q : Rates) := q.field ∘ clampPop

theorem clip_mem (x : ℝ) : unitClip x ∈ Icc (0 : ℝ) 1 :=
  ⟨le_max_left _ _,max_le zero_le_one (min_le_left _ _)⟩
theorem clip_of_unit {x : ℝ} (h : x ∈ Icc (0 : ℝ) 1) : unitClip x = x := by
  unfold unitClip; rw [min_eq_right h.2,max_eq_right h.1]
theorem clip_zero {x : ℝ} (h : x ≤ 0) : unitClip x = 0 :=
  max_eq_left ((min_le_right _ _).trans h)
theorem clip_one {x : ℝ} (h : 1 ≤ x) : unitClip x = 1 := by
  unfold unitClip; rw [min_eq_left h,max_eq_right zero_le_one]

theorem lip_clamp : LipschitzWith 1 clampPop := by
  have hc : LipschitzWith 1 unitClip := (LipschitzWith.id.const_min 1).const_max 0
  rw [lipschitzWith_iff_dist_le_mul]
  intro y z
  have h (x x' : ℝ) : dist (unitClip x) (unitClip x') ≤ dist x x' := by
    simpa using hc.dist_le_mul x x'
  simp only [clampPop,Prod.dist_eq,NNReal.coe_one,one_mul]
  exact max_le_max (h _ _) (max_le_max (h _ _) (max_le_max (h _ _) (h _ _)))

theorem bounded_lipschitz (q : Rates) :
    ∃ K L : ℝ≥0, LipschitzWith K q.boundedField ∧ ∀ y, ‖q.boundedField y‖ ≤ L := by
  let B : Set Population := Icc 0 1 ×ˢ Icc 0 1 ×ˢ Icc 0 1 ×ˢ Icc 0 1
  have hc : IsCompact B := isCompact_Icc.prod (isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc))
  have cv : Convex ℝ (Icc (0 : ℝ) 1) := convex_Icc _ _
  have cv' : Convex ℝ B := cv.prod (cv.prod (cv.prod cv))
  have hm (y : Population) : clampPop y ∈ B := ⟨clip_mem _,clip_mem _,clip_mem _,clip_mem _⟩
  have hd : ContDiff ℝ 1 q.field := by unfold field; fun_prop
  obtain ⟨K,hK⟩ := hd.contDiffOn.exists_lipschitzOnWith one_ne_zero cv' hc
  obtain ⟨C,hC⟩ := hc.exists_bound_of_continuousOn hd.continuous.continuousOn
  have h0 := (norm_nonneg _).trans (hC _ (hm 0))
  refine ⟨K,⟨C,h0⟩,?_,fun y => hC _ (hm y)⟩
  have h := hK.comp (lip_clamp.lipschitzOnWith (s := univ)) (fun y _ => hm y)
  simpa only [boundedField,mul_one,lipschitzOnWith_univ] using h

/-- Components of an ambient differentiable curve. -/
theorem projD {y : ℝ → Population} {v : Population} {t : ℝ} (h : HasDerivAt y v t) :
    HasDerivAt (fun s => (y s).1) v.1 t ∧
    HasDerivAt (fun s => (y s).2.1) v.2.1 t ∧
    HasDerivAt (fun s => (y s).2.2.1) v.2.2.1 t ∧
    HasDerivAt (fun s => (y s).2.2.2) v.2.2.2 t := by
  have h' := h.hasFDerivAt
  exact ⟨h'.fst.hasDerivAt.congr_deriv (by simp),h'.snd.fst.hasDerivAt.congr_deriv (by simp),
    h'.snd.snd.fst.hasDerivAt.congr_deriv (by simp),
    h'.snd.snd.snd.hasDerivAt.congr_deriv (by simp)⟩

def total (y : Population) := y.1+y.2.1+y.2.2.1+y.2.2.2

theorem totalD {y : ℝ → Population} {v : Population} {t : ℝ} (h : HasDerivAt y v t) :
    HasDerivAt (fun s => total (y s)) (total v) t := by
  obtain ⟨h1,h2,h3,h4⟩ := projD h
  exact ((h1.add h2).add h3).add h4

theorem total_field (q : Rates) (y : Population) : total (q.field y) = q.μ*(1-total y) := by
  simp only [field,total]; ring

theorem clamp_of_simplex {y : Population} (h : 0 ≤ y) (hs : total y ≤ 1) :
    clampPop y = y := by
  obtain ⟨hs₁,ha,hi,hr⟩ := h
  simp only [Prod.fst_zero,Prod.snd_zero] at hs₁ ha hi hr
  unfold total at hs
  unfold clampPop
  rw [clip_of_unit ⟨hs₁,by linarith⟩,clip_of_unit ⟨ha,by linarith⟩,
    clip_of_unit ⟨hi,by linarith⟩,clip_of_unit ⟨hr,by linarith⟩]

theorem total_clamp {y : Population} (h : 0 ≤ y) (hs : 1 ≤ total y) : 1 ≤ total (clampPop y) := by
  have a := (clip_mem y.1).1
  have b := (clip_mem y.2.1).1
  have c := (clip_mem y.2.2.1).1
  have d := (clip_mem y.2.2.2).1
  simp only [total,clampPop]
  rcases le_total 1 y.1 with h1 | h1
  · rw [clip_one h1]; linarith
  rcases le_total 1 y.2.1 with h2 | h2
  · rw [clip_one h2]; linarith
  rcases le_total 1 y.2.2.1 with h3 | h3
  · rw [clip_one h3]; linarith
  rcases le_total 1 y.2.2.2 with h4 | h4
  · rw [clip_one h4]; linarith
  rwa [clip_of_unit ⟨h.1,h1⟩,clip_of_unit ⟨h.2.1,h2⟩,
    clip_of_unit ⟨h.2.2.1,h3⟩,clip_of_unit ⟨h.2.2.2,h4⟩]

end Bio.sairs_global_stability_conjecture.Rates
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Rates
set_option maxHeartbeats 2000000

open Set Filter Topology Real
open Coeff

theorem clip_flow_nonneg {q : Rates} {y : ℝ → Population} (h0 : interior (y 0))
    (h : ∀ t : ℝ, HasDerivAt y (q.boundedField (y t)) t) :
    ∀ t ≥ 0, 0 ≤ y t := by
  have ha := q.hα
  have hβ := q.hβA
  have hβ' := q.hβI
  have hν := q.hν
  have hγ := q.hγ
  have hμ := q.hμ
  have hA := q.hδA
  have hI := q.hδI
  have hs : ∀ t ≥ 0, 0 ≤ (y t).1 := by
    apply stay_above (f := fun t => (y t).1) (d := fun t => (q.boundedField (y t)).1) h0.1.le
    intro t _
    refine ⟨(projD (h t)).1,fun ht => ?_⟩
    have hr := (clip_mem (y t).2.2.2).1
    simp only [boundedField,Function.comp_apply,field,clampPop,clip_zero ht,mul_zero,sub_zero]
    positivity
  have he : ∀ t ≥ 0, 0 ≤ (y t).2.1 := by
    apply stay_above (f := fun t => (y t).2.1) (d := fun t => (q.boundedField (y t)).2.1)
      h0.2.1.le
    intro t _
    refine ⟨(projD (h t)).2.1,fun ht => ?_⟩
    have hs' := (clip_mem (y t).1).1
    have hi := (clip_mem (y t).2.2.1).1
    simp only [boundedField,Function.comp_apply,field,clampPop,clip_zero ht,mul_zero,sub_zero,zero_add]
    positivity
  have hi : ∀ t ≥ 0, 0 ≤ (y t).2.2.1 := by
    apply stay_above (f := fun t => (y t).2.2.1)
      (d := fun t => (q.boundedField (y t)).2.2.1) h0.2.2.1.le
    intro t _
    refine ⟨(projD (h t)).2.2.1,fun ht => ?_⟩
    have he' := (clip_mem (y t).2.1).1
    simp only [boundedField,Function.comp_apply,field,clampPop,clip_zero ht,mul_zero,sub_zero]
    positivity
  have hr : ∀ t ≥ 0, 0 ≤ (y t).2.2.2 := by
    apply stay_above (f := fun t => (y t).2.2.2)
      (d := fun t => (q.boundedField (y t)).2.2.2) h0.2.2.2.1.le
    intro t _
    refine ⟨(projD (h t)).2.2.2,fun ht => ?_⟩
    have hs' := (clip_mem (y t).1).1
    have he' := (clip_mem (y t).2.1).1
    have hi' := (clip_mem (y t).2.2.1).1
    simp only [boundedField,Function.comp_apply,field,clampPop,clip_zero ht,mul_zero,sub_zero]
    positivity
  exact fun t ht => ⟨hs t ht,he t ht,hi t ht,hr t ht⟩

theorem clip_flow_mass {q : Rates} {y : ℝ → Population} (h0 : interior (y 0))
    (h : ∀ t : ℝ, HasDerivAt y (q.boundedField (y t)) t) :
    ∀ t ≥ 0, total (y t) = 1 := by
  have hn := clip_flow_nonneg h0 h
  have h1 : total (y 0) = 1 := h0.2.2.2.2
  have hd (t : ℝ) : HasDerivAt (fun s => total (y s)) (q.μ*(1-total (clampPop (y t)))) t := by
    rw [← total_field]
    exact totalD (h t)
  have hlo : ∀ t ≥ 0, 1 ≤ total (y t) := by
    apply stay_above (f := fun s => total (y s))
      (d := fun s => q.μ*(1-total (clampPop (y s)))) h1.ge
    intro t ht
    refine ⟨hd t,fun he => ?_⟩
    rw [clamp_of_simplex (hn t ht) he]
    exact mul_nonneg q.hμ (sub_nonneg.mpr he)
  have hhi : ∀ t ≥ 0, -1 ≤ -total (y t) := by
    apply stay_above (f := fun s => -total (y s))
      (d := fun s => -(q.μ*(1-total (clampPop (y s))))) (neg_le_neg h1.le)
    intro t ht
    exact ⟨(hd t).neg,fun he => neg_nonneg.mpr
      (mul_nonpos_of_nonneg_of_nonpos q.hμ
        (sub_nonpos.mpr (total_clamp (hn t ht) (neg_le_neg_iff.mp he))))⟩
  exact fun t ht => le_antisymm (neg_le_neg_iff.mp (hhi t ht)) (hlo t ht)

theorem stays_positive {f d : ℝ → ℝ} (C : ℝ) (h0 : 0 < f 0)
    (h : ∀ t ≥ 0, HasDerivAt f (d t) t ∧ 0 ≤ d t+C*f t) :
    ∀ t ≥ 0, 0 < f t := by
  let g := fun t => exp (C*t)*f t
  have hg (t : ℝ) (ht : 0 ≤ t) :
      HasDerivAt g (exp (C*t)*(d t+C*f t)) t := by
    apply ((((hasDerivAt_id t).const_mul C).exp).mul (h t ht).1).congr_deriv
    simp only [id_eq]; ring
  have h1 : ∀ t ≥ 0, f 0 ≤ g t := by
    apply stay_above (d := fun t => exp (C*t)*(d t+C*f t)) (show f 0 ≤ g 0 by simp [g])
    intro t ht
    exact ⟨hg t ht,fun _ => mul_nonneg (exp_pos _).le (h t ht).2⟩
  exact fun t ht => pos_of_mul_pos_right (h0.trans_le (h1 t ht)) (exp_pos _).le

theorem original_flow {q : Rates} {y : ℝ → Population} (h0 : interior (y 0))
    (h : ∀ t : ℝ, HasDerivAt y (q.boundedField (y t)) t) : q.Solves y := by
  have hn := clip_flow_nonneg h0 h
  have hm := clip_flow_mass h0 h
  have hd (t : ℝ) (ht : 0 ≤ t) : HasDerivAt y (q.field (y t)) t := by
    simpa only [boundedField,Function.comp_apply,clamp_of_simplex (hn t ht) (hm t ht).le] using h t
  refine ⟨fun t ht => (h t).continuousAt.continuousWithinAt,?_,fun t ht => projD (hd t ht.le)⟩
  have h₁ (t : ℝ) (ht : 0 ≤ t) : 0 ≤ (y t).1 := (hn t ht).1
  have h₂ (t : ℝ) (ht : 0 ≤ t) : 0 ≤ (y t).2.1 := (hn t ht).2.1
  have h₃ (t : ℝ) (ht : 0 ≤ t) : 0 ≤ (y t).2.2.1 := (hn t ht).2.2.1
  have h₄ (t : ℝ) (ht : 0 ≤ t) : 0 ≤ (y t).2.2.2 := (hn t ht).2.2.2
  have hs : ∀ t ≥ 0, 0 < (y t).1 := by
    apply stays_positive (f := fun t => (y t).1) (d := fun t => (q.field (y t)).1)
      (q.μ+q.ν+q.βA+q.βI) h0.1
    intro t ht
    refine ⟨(projD (hd t ht)).1,?_⟩
    have e := hm t ht
    unfold total at e
    have ha : (y t).2.1 ≤ 1 := by linarith [h₁ t ht,h₃ t ht,h₄ t ht]
    have hi : (y t).2.2.1 ≤ 1 := by linarith [h₁ t ht,h₂ t ht,h₄ t ht]
    simp only [field]
    nlinarith only [q.hμ,mul_nonneg q.hγ (h₄ t ht),
      mul_le_mul_of_nonneg_left ha (mul_nonneg q.hβA (h₁ t ht)),
      mul_le_mul_of_nonneg_left hi (mul_nonneg q.hβI (h₁ t ht))]
  have ha : ∀ t ≥ 0, 0 < (y t).2.1 := by
    apply stays_positive (f := fun t => (y t).2.1) (d := fun t => (q.field (y t)).2.1)
      (q.α+q.δA+q.μ) h0.2.1
    intro t ht
    refine ⟨(projD (hd t ht)).2.1,?_⟩
    simp only [field,sub_add_cancel]
    exact mul_nonneg (add_nonneg (mul_nonneg q.hβA (h₂ t ht))
      (mul_nonneg q.hβI (h₃ t ht))) (h₁ t ht)
  have hi : ∀ t ≥ 0, 0 < (y t).2.2.1 := by
    apply stays_positive (f := fun t => (y t).2.2.1) (d := fun t => (q.field (y t)).2.2.1)
      (q.δI+q.μ) h0.2.2.1
    intro t ht
    refine ⟨(projD (hd t ht)).2.2.1,?_⟩
    simp only [field,sub_add_cancel]
    exact mul_nonneg q.hα.le (h₂ t ht)
  have hr : ∀ t ≥ 0, 0 < (y t).2.2.2 := by
    apply stays_positive (f := fun t => (y t).2.2.2) (d := fun t => (q.field (y t)).2.2.2)
      (q.γ+q.μ) h0.2.2.2.1
    intro t ht
    refine ⟨(projD (hd t ht)).2.2.2,?_⟩
    simp only [field,sub_add_cancel]
    exact add_nonneg (add_nonneg (mul_nonneg q.hδA (h₂ t ht)) (mul_nonneg q.hδI (h₃ t ht)))
      (mul_nonneg q.hν (h₁ t ht))
  exact fun t ht => ⟨hs t ht,ha t ht,hi t ht,hr t ht,hm t ht⟩

end Bio.sairs_global_stability_conjecture.Rates
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture.Rates
open Filter Set Topology
open scoped NNReal
set_option maxHeartbeats 2000000

/-- Picard–Lindelöf on an arbitrary finite interval. The bound is global, so the
ball can be made large enough to contain the trajectory until either endpoint. -/
theorem finite_curve (f : Population → Population) {K L : ℝ≥0}
    (hk : LipschitzWith K f) (hl : ∀ y, ‖f y‖ ≤ L)
    (x : Population) (T : ℝ) (ht : 0 < T) :
    ∃ y : ℝ → Population, y 0 = x ∧ ∀ t ∈ Ioo (-T) T, HasDerivAt y (f (y t)) t := by
  let t₀ : Icc (-T) T := ⟨0,by constructor <;> linarith⟩
  let a : ℝ≥0 := ⟨(L : ℝ)*T,mul_nonneg L.coe_nonneg ht.le⟩
  have hp : IsPicardLindelof (fun _ => f) t₀ x a 0 L K := by
    refine ⟨fun _ _ => hk.lipschitzOnWith,fun _ _ => continuousOn_const,
      fun _ _ z _ => hl z,?_⟩
    simp [t₀,a]
    exact le_rfl
  obtain ⟨y,h0,hd⟩ := hp.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  exact ⟨y,h0,fun t h => (hd t (Ioo_subset_Icc_self h)).hasDerivAt (Icc_mem_nhds h.1 h.2)⟩

theorem global_curve (f : Population → Population) {K L : ℝ≥0}
    (hk : LipschitzWith K f) (hl : ∀ y, ‖f y‖ ≤ L) (x : Population) :
    ∃ y : ℝ → Population, y 0 = x ∧ ∀ t, HasDerivAt y (f (y t)) t := by
  let b := fun u : ℝ => |u|+1
  have hb (u : ℝ) : 0 < b u := by unfold b; positivity
  have hu (u : ℝ) : u ∈ Ioo (-b u) (b u) :=
    abs_lt.mp (by unfold b; linarith)
  choose Y Y0 Yd using fun u : ℝ => finite_curve f hk hl x (b u) (hb u)
  have he (u s : ℝ) (hs : s ∈ Ioo (-b u) (b u)) : Y u s = Y s s := by
    let d := min (b u) (b s)
    have hd := lt_min (hb u) (hb s)
    have h0 : (0 : ℝ) ∈ Ioo (-d) d := ⟨neg_lt_zero.mpr hd,hd⟩
    have hu' : Ioo (-d) d ⊆ Ioo (-b u) (b u) :=
      Ioo_subset_Ioo (neg_le_neg (min_le_left _ _)) (min_le_left _ _)
    have hs' : Ioo (-d) d ⊆ Ioo (-b s) (b s) :=
      Ioo_subset_Ioo (neg_le_neg (min_le_right _ _)) (min_le_right _ _)
    have hmem : s ∈ Ioo (-d) d :=
      abs_lt.mp (lt_min (abs_lt.mpr hs) (abs_lt.mpr (hu s)))
    exact ODE_solution_unique_of_mem_Ioo (v := fun _ => f) (s := fun _ => univ)
      (fun _ _ => hk.lipschitzOnWith) h0 (f := Y u) (g := Y s)
      (fun t ht => ⟨Yd u t (hu' ht),trivial⟩) (fun t ht => ⟨Yd s t (hs' ht),trivial⟩)
      ((Y0 u).trans (Y0 s).symm) hmem
  refine ⟨fun u => Y u u,Y0 0,fun t => (Yd t t (hu t)).congr_of_eventuallyEq ?_⟩
  filter_upwards [Ioo_mem_nhds (hu t).1 (hu t).2] with s hs
  exact (he t s hs).symm

theorem forward_exists (q : Rates) (x : Population) (hx : interior x) :
    ∃ y : ℝ → Population, y 0 = x ∧ q.Solves y := by
  obtain ⟨K,L,hk,hl⟩ := q.bounded_lipschitz
  obtain ⟨y,h0,h⟩ := global_curve _ hk hl x
  exact ⟨y,h0,original_flow (h0.symm ▸ hx) h⟩

theorem right_deriv {q : Rates} {y : ℝ → Population} (h : q.Solves y) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivWithinAt y (q.boundedField (y t)) (Ici t) t := by
  obtain ⟨K,L,hk,_⟩ := q.bounded_lipschitz
  have hd (s : ℝ) (hs : 0 < s) : HasDerivAt y (q.boundedField (y s)) s := by
    obtain ⟨a,b,c,d⟩ := h.2.2 s hs
    obtain ⟨hs₁,ha,hi,hr,he⟩ := h.2.1 s hs.le
    have h' : (0 : Population) ≤ y s := ⟨hs₁.le,ha.le,hi.le,hr.le⟩
    rw [boundedField,Function.comp_apply,clamp_of_simplex h' (le_of_eq he)]
    exact a.prodMk (b.prodMk (c.prodMk d))
  apply hasDerivWithinAt_Ici_of_tendsto_deriv (s := Ioi t)
  · exact fun s hs => (hd s (lt_of_le_of_lt ht hs)).differentiableAt.differentiableWithinAt
  · exact (h.1 t ht).mono (Ioi_subset_Ici_iff.mpr ht)
  · exact self_mem_nhdsWithin
  · have hc : ContinuousWithinAt y (Ioi t) t := (h.1 t ht).mono (Ioi_subset_Ici_iff.mpr ht)
    apply (hk.continuous.continuousAt.tendsto.comp hc).congr'
    filter_upwards [self_mem_nhdsWithin] with s hs
    exact (hd s (lt_of_le_of_lt ht hs)).deriv.symm

theorem forward_unique (q : Rates) (y z : ℝ → Population) (hy : q.Solves y)
    (hz : q.Solves z) (he : y 0 = z 0) : ∀ t ≥ 0, y t = z t := by
  obtain ⟨K,_,hk,_⟩ := q.bounded_lipschitz
  intro t ht
  exact ODE_solution_unique (v := fun _ => q.boundedField) (a := 0) (b := t) (fun _ => hk)
    (hy.1.mono Icc_subset_Ici_self) (fun u hu => right_deriv hy u hu.1)
    (hz.1.mono Icc_subset_Ici_self) (fun u hu => right_deriv hz u hu.1)
    he (show t ∈ Icc 0 t from ⟨ht,le_rfl⟩)

end Bio.sairs_global_stability_conjecture.Rates
end

/-! ## 17. Conclusion -/

namespace Bio.sairs_global_stability_conjecture

theorem proof : type_of% @_root_.Bio.sairs_global_stability_conjecture.statement := by
  intro q h
  constructor
  · intro x hx
    obtain ⟨y,h0,hy⟩ := q.forward_exists x hx
    exact ⟨y,h0,hy,fun z hz hs => q.forward_unique y z hy hs (h0.trans hz.symm)⟩
  · obtain ⟨p,c⟩ := q.exists_coeff h
    obtain ⟨E⟩ := p.exists_energy p.integrate
    exact stability_of_energy c E

end Bio.sairs_global_stability_conjecture
