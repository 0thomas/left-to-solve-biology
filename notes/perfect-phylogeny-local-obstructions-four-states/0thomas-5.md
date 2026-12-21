# A Lean reduction of four-state locality to eight taxa

0thomas with OpenAI Codex (gpt-6), December 2026. A verification supplement for [desk candidate #17821](https://github.com/0thomas/left-to-solve-biology/tree/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-4). The problem's certified interval covers the five-column grid. This supplement concerns the proposed upper bound.

## Result

The main **unconditional** theorem is `eight_only_reduction`. If five-locality fails on trees for complete unordered four-state characters, there is an obstruction on **exactly eight taxa** of one of these two forms.

* There are five columns, with a designated column having at most three states.
* There are six to nine columns.

Repeated rows are allowed. The theorem supplies a useful pivot, a resolved display of all its companions, and the corresponding minimal cover in either case.

The theorem `threshold_on_eight` states that the exact tree threshold is five **conditional on** `EightCoverCheck`. The latter asks that every minimal cover on eight taxa have size at most four, with a full-arity pivot for equality. The equivalence `check_iff_obstructions` connects this to the obstruction formulation above, with no upper restriction on the number of columns in the test. The sharp grid lower bound is unconditional.

Lean checks the reduction, the small six-row geometry calculations, the grid lower bound and the conversion to labelled tree displays. The eight-taxon computation is an explicit premise. Its external checks are the [Python program](https://github.com/0thomas/left-to-solve-biology/blob/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-4/run.py) and the [independent C++ implementation](https://github.com/0thomas/left-to-solve-biology/blob/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/notes/perfect-phylogeny-local-obstructions-four-states/0thomas-4.md). The reduction does not use any computation on twelve taxa. No output from the external searches is imported into Lean.

## Dependencies and credit

This extension depends on the [formalization by bigdog69-lab in PR #1003](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1003), specifically [FourStatePhylogeny.lean at 5ead46d5](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/FourStatePhylogeny.lean). That work supplies the definitions, grid proof, singleton and arity lemmas, merger and split counts, twelve-taxon reduction, cover framework and equivalence to trees. Its two external checks concern eight and twelve taxa. The code here turns the eight-taxon calculation into the sole external check.

The generator verifies the original source hash and edits a local copy. It changes the column hypothesis from ten to nine in four lemmas and the residual size estimate from eight to seven in one of them. Two older callers use the weaker hypotheses by arithmetic. It also makes six auxiliary declarations visible. Lean checks the edited dependency from source. These edits preserve the statements defining compatibility, tree displays, obstructions and covers.

For the underlying mathematics see [Lane Watkins, revision 6](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1), and the work of npnelson, ururk, Darby Bailey, magnusbjorklof, Tysxnj, Wu and Peng, and retiredrats credited in [the main note](https://github.com/0thomas/left-to-solve-biology/blob/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-4/README.md). The threshold was previously proposed. This supplement contributes a smaller formal reduction and a way to verify it.

## Replay

Use Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. The [biology repository at 40df138e](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) supplies the pinned Lake project. Put `Threshold.lean` and `tighten.py` in a fresh directory at its root, named `review-eight` below. Download the source of the pinned dependency into that directory. Run from the repository root with its dependencies available.

```sh
curl -fLSs 'https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/FourStatePhylogeny.lean' -o review-eight/FourStatePhylogeny.lean
lake build $(sed -n 's/^import //p' review-eight/FourStatePhylogeny.lean)
export LEAN_PATH=".:$(lake env printenv LEAN_PATH)"
cd review-eight
python3 -I tighten.py
sha256sum FourStatePhylogeny.lean TightBase.lean Threshold.lean
lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o TightBase.olean TightBase.lean
lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o Threshold.olean Threshold.lean
```

The Python step uses only the standard library. The following SHA-256 values identify the files used for the clean replay.

| File | SHA-256 |
| --- | --- |
| FourStatePhylogeny.lean | `17ca0e45ae035ac8b01515f9924db89f7a3aaed30666c522847d63189881c159` |
| TightBase.lean | `843c87767a5b639e724cf0f2965df2d150fae98eae61e15a368170fdc165822a` |
| Threshold.lean | `e0d91f9d853a888f85a14546a61541412d3b663cdd6f853999ab1509a1bacb8f` |

The clean replay completed in about 17 seconds after the dependencies had built. The three concluding axiom reports contain only `propext`, `Classical.choice` and `Quot.sound`.

## Reading guide

1. **High through Events** exclude eight or more columns when there are at least nine taxa and the arity check holds. A singleton count supplies a two-gap column with one private gap. For a fixed side of the other gap, gluing at the private one realizes both clear placements. The omission bounds then force two opposite free placements.
2. **Changes through Core** use the fact that turning either letter of a blocked placement clears the split. Two crossing states must therefore contain both gap values between them. Separating cuts in the two free placements rule out extra rows in each of the three configurations. For instance, in the mixed cases the states of the two new columns cannot form a certain three-edge walk. This replaces the incidence-forest argument in the informal note.
3. **Chains and SplitSix** certify paths avoiding each of the six row types in each configuration. Every display of a triple can expose the split of any one type. That split depends only on the first two columns. Two choices of the third column violate the split count for seven columns.
4. **TripleCount through Inside** treat a marked cell. A failure would need two columns to lose states. Counting singleton positions gives a contradiction.
5. **SixShapes through Assemble** certify the two possible central shapes by finite kernel reduction. Any separator dividing a cell is constant on its complement. Replace it with a separator from that cell's marked display. The other separators are constant on every cell and are compatible through a common choice of central shape. This constructs a full display and excludes six columns.
6. **EightOnly** pads rows, extracts the obstruction and relates it to the minimal-cover search. In particular, `First.at_most_eight` depends on the arity check alone.

## Files

Save the two source listings under the filenames given below, keeping the final newline. The log records a clean local replay.

### tighten.py

SHA-256 `f018f90395a66bae873da7c8543939e4a9e34947b6ef70af19214dc9f5456c13`

```python
"""Generate a local dependency from the review package of bigdog69-lab.

Upstream FourStatePhylogeny.lean must be supplied at the pinned revision
5ead46d5822e4291b7c0cc372394dacaba4da564 described in README.md.
No source from that file is included here.
"""
from pathlib import Path
from hashlib import sha256
src=Path('FourStatePhylogeny.lean').read_text()
assert sha256(src.encode()).hexdigest()=='17ca0e45ae035ac8b01515f9924db89f7a3aaed30666c522847d63189881c159'
for name in ['no_block_singleton','exists_spanning','sparse_of_fixed','First.unblocked_impossible']:
    start=src.index('theorem '+name+' ')
    end=src.index('\nend ',start)
    part=src[start:end]
    assert part.count('10 ≤ C.card')==1
    part=part.replace('10 ≤ C.card','9 ≤ C.card')
    if name=='no_block_singleton':
        assert part.count('8 ≤ J.card')==1
        part=part.replace('8 ≤ J.card','7 ≤ J.card')
    src=src[:start]+part+src[end:]
# The older callers know there are at least ten columns.
src=src.replace('h.unblocked_impossible hk many','h.unblocked_impossible (by omega) many')
src=src.replace('no_block_singleton h hk hi','no_block_singleton h (by omega) hi')
src=src.replace('a first failure with at least ten columns','a first failure with at least nine columns')
src=src.replace('in a first failure with ten or more columns','in a first failure with nine or more columns')
# Expose already proved auxiliary facts used by the new argument.
a=src.index('namespace PivotSelection')
b=src.index('end PivotSelection')
part=src[a:b]
for name in ['budget','parts']:
    part=part.replace('private theorem '+name+' ','theorem '+name+' ')
src=src[:a]+part+src[b:]
a = src.index('namespace Two\n')
b = src.index('end Two\n',a)
part = src[a:b]
for name in ['def closed','theorem noncross','theorem separate','theorem expose_congr']:
    assert part.count('private '+name+' ') == 1
    part = part.replace('private '+name+' ',name+' ')
src = src[:a]+part+src[b:]
Path('TightBase.lean').write_text(src)
```

### Threshold.lean

SHA-256 `e0d91f9d853a888f85a14546a61541412d3b663cdd6f853999ab1509a1bacb8f`

```lean
import TightBase

/-!
# Four-state perfect phylogeny reduces to eight taxa

0thomas with OpenAI Codex (gpt-6), December 2026.

This file proves the reduction and a conditional threshold theorem.
The external eight-taxon computation is an explicit hypothesis.
See README.md for the pinned dependency, credits, and replay commands.
-/

/-! ## High -/

/-!
For the eight-leaf reduction, the large-column case can be isolated
before the two-gap argument. Here the tightened estimates in the dependency
allow us to use the block argument with nine columns.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4}

theorem First.covered (h : First X C M) {x : α} (hx : x ∈ X) :
    ∃ i ∈ C, x ∈ Singles X (M i) := by
  classical
  obtain ⟨i,hi,hu⟩ := singleton_required h.bad (fun _ hY => h.row hY)
    (fun _ hi => h.erase hi) (le_trans (by decide) h.size) hx
  exact ⟨i,hi,mem_singles.mpr ⟨hx,fun u hu' v hv eu ev =>
    (hu u hu' eu).trans (hu v hv ev).symm⟩⟩

theorem First.high (h : First X C M) (he : EightTest)
    (hn : 9 ≤ X.card) : C.card ≤ 7 := by
  classical
  by_contra! h8
  have full := eight_full he X C
  have three (i) (hi : i ∈ C) : Three X (M i) :=
    three_nonsingletons_of_full_arity h h8 hi full
  have few (i) (hi : i ∈ C) : (Singles X (M i)).card ≤ 1 := by
    refine card_le_one.mpr ?_
    intro u hu v hv
    obtain ⟨hu,su⟩ := mem_singles.mp hu
    obtain ⟨hv,sv⟩ := mem_singles.mp hv
    exact su u hu v hv rfl ((three i hi).unique sv su)
  have hc := h.small_columns
  have h9 := h.row_budget few
  apply h.unblocked_impossible (by omega) three
  intro i hi a blocked
  by_cases hs : (Singles X (M i)).Nonempty
  · obtain ⟨x,hx⟩ := hs
    obtain ⟨hx,sx⟩ := mem_singles.mp hx
    exact no_block_singleton h (by omega) hi (three i hi) hx sx blocked
  have sub : X ⊆ (C.erase i).biUnion (fun j => Singles X (M j)) := by
    intro x hx
    obtain ⟨j,hj,hxj⟩ := h.covered hx
    refine mem_biUnion.mpr ⟨j,mem_erase.mpr ⟨?_,hj⟩,hxj⟩
    rintro rfl
    exact hs ⟨x,hxj⟩
  have bd := (card_le_card sub).trans
    (card_biUnion_le_card_mul (C.erase i) (fun j => Singles X (M j)) 1
      (fun j hj => few j (mem_erase.mp hj).2))
  have := card_erase_add_one hi
  omega

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Select -/

/-!
Select a column with two singleton taxa, one of them private.
Restrict the existing Pivot predicate to the one-column family so it
requires no privacy assumption. Only y will need the stronger property.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4}
  {i : β} {x y : α} {a b : Fin 4}

structure Corner (X : Finset α) (C : Finset β) (M : β → α → Fin 4)
    (i : β) (x y : α) (a b : Fin 4) : Prop where
  hi : i ∈ C
  base : Pivot X {i} M i x y a b
  priv : ∀ j ∈ C, j ≠ i → ¬ SparseState X (M j) (M j y)

theorem Corner.flip (p : Corner X C M i x y a b) :
    Corner X C M i x y b a := ⟨p.hi,p.base.flip,p.priv⟩

theorem First.corner (h : First X C M) (hc : C.card < X.card) :
    ∃ i x y a b, Corner X C M i x y a b := by
  classical
  let S := fun j => Singles X (M j)
  let Q := X.filter fun u => (C.filter fun j => u ∈ S j).card = 1
  let P := fun j => Q.filter fun u => u ∈ S j
  have budget : X.card * 2 ≤ (∑ j ∈ C, (S j).card) + Q.card :=
    PivotSelection.budget (fun _ hx => h.covered hx)
  have lower : Q.card ≤ ∑ j ∈ C, (P j).card := by
    have sub : Q ⊆ C.biUnion P := by
      intro u hu
      obtain ⟨j,hj,huj⟩ := h.covered (mem_filter.mp hu).1
      exact mem_biUnion.mpr ⟨j,hj,mem_filter.mpr ⟨hu,huj⟩⟩
    exact (card_le_card sub).trans card_biUnion_le
  obtain ⟨i,hi,large⟩ : ∃ i ∈ C, 2 < (S i).card + (P i).card := by
    by_contra! lim
    have bound := sum_le_sum lim
    rw [sum_add_distrib] at bound
    have total : (∑ _j ∈ C, 2) = C.card * 2 := by simp
    omega
  have ub : (S i).card ≤ 2 := singles_le h hi
  have sub : P i ⊆ S i := fun _ hz => (mem_filter.mp hz).2
  have le := card_le_card sub
  obtain ⟨y,hyp⟩ := card_pos.mp (show 0 < (P i).card by omega)
  have ysi := sub hyp
  obtain ⟨hy,sy⟩ := mem_singles.mp ysi
  obtain ⟨x,hxi,hxy⟩ : ∃ x ∈ S i, x ≠ y := by
    have := card_erase_add_one ysi
    obtain ⟨x,hx⟩ := card_pos.mp (show 0 < ((S i).erase y).card by omega)
    exact ⟨x,(mem_erase.mp hx).2,(mem_erase.mp hx).1⟩
  obtain ⟨hx,sx⟩ := mem_singles.mp hxi
  obtain ⟨a,b,ab,na,nb⟩ := essential_states h.bad (h.erase hi)
  refine ⟨i,x,y,a,b,hi,⟨mem_singleton_self _,hx,hy,hxy,ab,na,nb,sx,sy,
    PivotSelection.parts hx hy hxy ab na nb sx sy,?_,?_⟩,?_⟩
  · intro j hj ne
    exact (ne (mem_singleton.mp hj)).elim
  · intro j hj ne
    exact (ne (mem_singleton.mp hj)).elim
  · intro j hj ne hs
    have hq : y ∈ Q := (mem_filter.mp hyp).1
    have uniq := card_le_one.mp (mem_filter.mp hq).2.le
    exact ne (uniq j (mem_filter.mpr ⟨hj,mem_singles.mpr ⟨hy,hs⟩⟩)
      i (mem_filter.mpr ⟨hi,ysi⟩))

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Place -/

/-!
Cuts for a two-block column. A clear cut has at most one crossing
state per retained column. If both choices at y are clear, gluing
at y realizes both choices. Omission sets are bounded by merger counts.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {C D : Finset β} {M : β → α → Fin 4}
  {i : β} {x y : α} {a b : Fin 4} {s : α → Bool}

def Clear (X : Finset α) (c : α → Fin 4) (s : α → Bool) : Prop :=
  ∀ r ∈ X, ∀ t ∈ X, c r = c t → s r ≠ s t →
  ∀ u ∈ X, ∀ v ∈ X, c u = c v → c u ≠ c r → s u = s v

theorem Exposes.clear (e : Exposes X D M s) (hi : i ∈ D) :
    Clear X (M i) s := by
  obtain ⟨H,hs,nc,display⟩ := e
  intro r hr t ht rt st u hu v hv uv ur
  obtain ⟨q,hq,sep⟩ := display i hi _ _ ur
  have rq : r ∈ shore X q false := mem_filter.mpr ⟨hr,(sep r hr).2 rfl⟩
  have tq : t ∈ shore X q false := mem_filter.mpr ⟨ht,(sep t ht).2 rt.symm⟩
  have uq : u ∈ shore X q true := mem_filter.mpr ⟨hu,(sep u hu).1 rfl⟩
  have vq : v ∈ shore X q true := mem_filter.mpr ⟨hv,(sep v hv).1 uv.symm⟩
  cases sr : s r <;> cases et : s t
  · exact (st (sr.trans et.symm)).elim
  · exact (nc q hq s hs).opposite_eq tq rq et sr uq vq
  · exact (nc q hq s hs).opposite_eq rq tq sr et uq vq
  · exact (st (sr.trans et.symm)).elim

theorem Exposes.subcolumns (e : Exposes X D M s) (sub : C ⊆ D) :
    Exposes X C M s := by
  obtain ⟨H,hs,nc,disp⟩ := e
  exact ⟨H,hs,nc,fun j hj => disp j (sub hj)⟩

theorem Exposes.merge [DecidableEq α] [DecidableEq β] (e : Exposes X D M s)
    (sep : Separates X (M i) a b s) (ab : a ≠ b)
    (sp : ∀ d, d ≠ a → d ≠ b → SparseState X (M i) d)
    {d : Bool} (hd : s x = d) :
    Compatible X D (mergeAt M i x (if d then a else b)) := by
  obtain ⟨H,hs,nc,disp⟩ := e
  refine ⟨Two.closed X H, Two.noncross nc, ?_⟩
  intro j hj
  by_cases ji : j = i
  · subst j
    refine Two.separate (a := a) (b := b) ?_ hs ?_
    · intro f fa fb
      have prior (u : α) (hu : mergeAt M i x (if d then a else b) i u = f) :
          M i u = f := by
        by_cases ux : u = x
        · cases d <;> simp [mergeAt,ux,Ne.symm fa,Ne.symm fb] at hu
        · simpa [mergeAt,ux] using hu
      exact fun u hu v hv eu ev => sp f fa fb u hu v hv (prior u eu) (prior v ev)
    · intro u hu
      by_cases ux : u = x
      · cases d <;> simp [mergeAt,ux,hd,ab,Ne.symm ab]
      · simpa [mergeAt,ux] using sep u hu
  · intro l m lm
    obtain ⟨t,ht,st⟩ := disp j hj l m lm
    rw [merge_other _ _ _ _ ji]
    exact ⟨t,Or.inl (Or.inl ht),st⟩

namespace Corner

variable [DecidableEq α] (p : Corner X C M i x y a b)

def cut (_p : Corner X C M i x y a b) (d f : Bool) (z : α) : Bool :=
  if z = y then f else if z = x then d else decide (M i z = a)

@[simp] theorem cut_y (d f) : p.cut d f y = f := by simp [cut]

@[simp] theorem cut_x (d f) : p.cut d f x = d := by simp [cut,p.base.ne]

theorem cut_sep (d f) : Separates X (M i) a b (p.cut d f) := by
  intro u _
  constructor
  · intro e
    have ux : u ≠ x := fun k => p.base.na ((congrArg (M i) k).symm.trans e ▸ p.base.sx)
    have uy : u ≠ y := fun k => p.base.na ((congrArg (M i) k).symm.trans e ▸ p.base.sy)
    simp [cut,ux,uy,e]
  · intro e
    have ux : u ≠ x := fun k => p.base.nb ((congrArg (M i) k).symm.trans e ▸ p.base.sx)
    have uy : u ≠ y := fun k => p.base.nb ((congrArg (M i) k).symm.trans e ▸ p.base.sy)
    simp [cut,ux,uy,e,Ne.symm p.base.ab]

theorem some_cut (hi : i ∈ D) (hc : Compatible X D M) :
    ∃ d f, Exposes X D M (p.cut d f) := by
  obtain ⟨H,nc,disp⟩ := hc
  obtain ⟨q,hq,sep⟩ := disp i hi a b p.base.ab
  refine ⟨q x,q y,Two.expose_congr (t := q) ⟨H,hq,nc,disp⟩ ?_⟩
  intro u hu
  rcases p.base.parts u hu with rfl | rfl | ea | eb
  · exact p.cut_x _ _
  · exact p.cut_y _ _
  · exact ((p.cut_sep _ _ u hu).1 ea).trans ((sep u hu).1 ea).symm
  · exact ((p.cut_sep _ _ u hu).2 eb).trans ((sep u hu).2 eb).symm

theorem same_off {u : α} (hu : u ≠ y) (d f g) : p.cut d f u = p.cut d g u := by
  simp [cut,hu]

theorem no_link (sub : D ⊆ C) {d : Bool}
    (clear : ∀ j ∈ D, ∀ f, Clear X (M j) (p.cut d f)) (j : β) (hj : j ∈ D)
    (u : α) (hu : u ∈ X.erase y) (v : α) (hv : v ∈ X.erase y)
    (same : M j u = M j v) (off : M j u ≠ M j y) :
    p.cut d false u = p.cut d false v := by
  obtain ⟨uy,hu⟩ := mem_erase.mp hu
  obtain ⟨vy,hv⟩ := mem_erase.mp hv
  by_cases ji : j = i
  · subst j
    by_cases ux : u = x
    · have vx := p.base.sx v hv x p.base.hx (same.symm.trans (congrArg (M i) ux)) rfl
      rw [ux,vx]
    have vx : v ≠ x := fun e => ux (p.base.sx u hu x p.base.hx
      (same.trans (congrArg (M i) e)) rfl)
    simp [cut,ux,vx,uy,vy,same]
  obtain ⟨r,hr,t,ht,re,te,rt⟩ := nonsparse_pair (p.priv j (sub hj) ji)
  obtain ⟨w,hw,wy,we⟩ : ∃ w ∈ X, w ≠ y ∧ M j w = M j y := by
    by_cases ry : r = y
    · exact ⟨t,ht,fun e => rt (ry.trans e.symm),te⟩
    exact ⟨r,hr,ry,re⟩
  let f := !(p.cut d false w)
  have diff : p.cut d f y ≠ p.cut d f w := by
    rw [p.cut_y,p.same_off wy d f false]
    simp [f]
  rw [p.same_off uy d false f,p.same_off vy d false f]
  exact clear j hj f y p.base.hy w hw we.symm diff u hu v hv same off

theorem both (h : First X C M) (sub : D ⊆ C) {d : Bool}
    (clear : ∀ j ∈ D, ∀ f, Clear X (M j) (p.cut d f)) (f : Bool) :
    Exposes X D M (p.cut d f) := by
  let q := p.cut d false
  have sides (l : Bool) : Compatible (Gluing.side X y q l) C M := by
    apply h.row
    cases l
    · obtain ⟨r,hr,_,_,er,_,_⟩ := nonsparse_pair p.base.na
      have ry : r ≠ y := fun k => p.base.na ((congrArg (M i) k).symm.trans er ▸ p.base.sy)
      exact Gluing.side_strict p.base.hy (mem_erase.mpr ⟨ry,hr⟩)
        (by simp [q,(p.cut_sep d false r hr).1 er])
    · obtain ⟨r,hr,_,_,er,_,_⟩ := nonsparse_pair p.base.nb
      have ry : r ≠ y := fun k => p.base.nb ((congrArg (M i) k).symm.trans er ▸ p.base.sy)
      exact Gluing.side_strict p.base.hy (mem_erase.mpr ⟨ry,hr⟩)
        (by simp [q,(p.cut_sep d false r hr).2 er])
  unfold Compatible at sides
  choose H localH using sides
  let U := Gluing.union y q H
  have nc : ∀ r ∈ U, ∀ t ∈ U, Noncross X r t :=
    Gluing.union_noncross (fun l => (localH l).1)
  have works : ∀ j ∈ D, ∀ e g : Fin 4, e ≠ g → ∃ t ∈ U, Separates X (M j) e g t :=
    fun j hj e g eg => Gluing.union_separates (fun l => (localH l).2 j (sub hj) e g eg)
      (p.no_link sub clear j hj)
  refine ⟨Two.closed X U,Or.inl ?_,Two.noncross nc,?_⟩
  · cases f
    · left
      refine ⟨true,Gluing.apart y,Or.inr rfl,?_⟩
      funext u
      by_cases uy : u = y
      · simp [Gluing.apart,Gluing.project,q,uy]
      cases he : p.cut d false u <;> simp [Gluing.apart,Gluing.project,q,he,uy]
    · right
      refine ⟨false,Gluing.apart y,Or.inr rfl,?_⟩
      funext u
      by_cases uy : u = y
      · simp [Gluing.apart,Gluing.project,q,uy]
      rw [p.same_off uy d true false]
      cases he : p.cut d false u <;> simp [Gluing.apart,Gluing.project,q,he,uy]
  · intro j hj e g eg
    obtain ⟨t,ht,st⟩ := works j hj e g eg
    exact ⟨t,Or.inl (Or.inl ht),st⟩

end Corner
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Square -/

/-!
The four corners of a two-by-two array. U is the set of allowable
omissions. T d f records successes, B d f the individual blockers.
Only at y (the second coordinate) do we assume a gluing rule.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {β : Type} [DecidableEq β]

def xSide (T : Bool → Bool → Finset β) (d : Bool) := T d false ∪ T d true
def ySide (T : Bool → Bool → Finset β) (f : Bool) := T false f ∪ T true f

structure Square (U : Finset β) (T B : Bool → Bool → Finset β) : Prop where
  size : 5 ≤ U.card
  inside : ∀ d f, T d f ⊆ U
  cover : ∀ j ∈ U, ∃ d f, j ∈ T d f
  xcap : ∀ d, (xSide T d).card ≤ 3
  ycap : ∀ f, (ySide T f).card ≤ 3
  blockers : ∀ d f, B d f ⊆ U
  avoid : ∀ d f, ∀ j ∈ T d f, B d f ⊆ {j}
  release : ∀ d, ∀ j ∈ U, (∀ f, B d f ⊆ {j}) → ∀ f, j ∈ T d f
  guarded : ∀ d, ∃ f, (B d f).Nonempty

theorem bool_two : ∀ d e : Bool, d = e ∨ d = !e := by decide

namespace Square

variable {U : Finset β} {T B : Bool → Bool → Finset β}
  {j : β} {d f : Bool} (s : Square U T B)

theorem mem_x : j ∈ xSide T d ↔ ∃ f, j ∈ T d f := by
  simp [xSide,Bool.exists_bool]

theorem mem_y : j ∈ ySide T f ↔ ∃ d, j ∈ T d f := by
  simp [ySide,Bool.exists_bool]

include s

theorem either_x (d : Bool) : U ⊆ xSide T d ∪ xSide T (!d) := by
  intro j hj
  obtain ⟨e,g,hg⟩ := s.cover j hj
  rcases bool_two e d with rfl | rfl
  · exact mem_union.mpr (Or.inl (mem_x.mpr ⟨g,hg⟩))
  · exact mem_union.mpr (Or.inr (mem_x.mpr ⟨g,hg⟩))

theorem either_y (f : Bool) : U ⊆ ySide T f ∪ ySide T (!f) := by
  intro j hj
  obtain ⟨e,g,hg⟩ := s.cover j hj
  rcases bool_two g f with rfl | rfl
  · exact mem_union.mpr (Or.inl (mem_y.mpr ⟨e,hg⟩))
  · exact mem_union.mpr (Or.inr (mem_y.mpr ⟨e,hg⟩))

theorem min_x (d : Bool) : U.card ≤ (xSide T d).card + 3 :=
  ((card_le_card (s.either_x d)).trans (card_union_le _ _)).trans
    (Nat.add_le_add_left (s.xcap (!d)) _)

theorem min_y (f : Bool) : U.card ≤ (ySide T f).card + 3 :=
  ((card_le_card (s.either_y f)).trans (card_union_le _ _)).trans
    (Nat.add_le_add_left (s.ycap (!f)) _)

theorem small (hb : (B d f).Nonempty) : (T d f).card ≤ 1 := by
  obtain ⟨j,hj⟩ := hb
  apply card_le_one.mpr
  intro l hl k hk
  exact (mem_singleton.mp (s.avoid d f l hl hj)).symm.trans
    (mem_singleton.mp (s.avoid d f k hk hj))

theorem promote (free : B d f = ∅) : xSide T d ⊆ T d f := by
  intro j hj
  obtain ⟨g,hg⟩ := mem_x.mp hj
  by_cases gf : g = f
  · exact gf ▸ hg
  refine s.release d j (s.inside d g hg) ?_ f
  intro l
  have two : ∀ l g f : Bool, g ≠ f → l = f ∨ l = g := by decide
  rcases two l g f gf with rfl | rfl
  · rw [free]
    exact empty_subset _
  · exact s.avoid d _ j hg

theorem x_to_y (free : B d f = ∅) : xSide T d ⊆ ySide T f :=
  fun _ hj => mem_y.mpr ⟨d,s.promote free hj⟩

theorem free_row (d : Bool) : ∃ f, B d f = ∅ := by
  by_contra! h
  have low := s.size
  have hs : ∀ f, (T d f).card ≤ 1 := fun f => s.small (h f)
  have thin : (xSide T d).card ≤ 2 :=
    (card_union_le _ _).trans (Nat.add_le_add (hs false) (hs true))
  have other : ∃ f, B (!d) f = ∅ := by
    by_contra! none
    have gs : ∀ f, (T (!d) f).card ≤ 1 := fun f =>
      s.small (none f)
    have thin' : (xSide T (!d)).card ≤ 2 :=
      (card_union_le _ _).trans (Nat.add_le_add (gs false) (gs true))
    have := (card_le_card (s.either_x d)).trans (card_union_le _ _)
    omega
  obtain ⟨f,hf⟩ := other
  have sub : U ⊆ ySide T f ∪ T d (!f) := by
    intro j hj
    rcases mem_union.mp (s.either_x d hj) with hx | hx
    · obtain ⟨e,he⟩ := mem_x.mp hx
      rcases bool_two e f with rfl | rfl
      · exact mem_union.mpr (.inl (mem_y.mpr ⟨d,he⟩))
      · exact mem_union.mpr (.inr he)
    · exact mem_union.mpr (.inl (s.x_to_y hf hx))
  have := (card_le_card sub).trans (card_union_le _ _)
  have := s.ycap f
  have := hs (!f)
  omega

theorem one_free (free : B d f = ∅) : (B d (!f)).Nonempty := by
  obtain ⟨l,h⟩ := s.guarded d
  rcases bool_two l f with rfl | rfl
  · exact (h.ne_empty free).elim
  · exact h

theorem opposite (free : B d f = ∅) : B (!d) (!f) = ∅ := by
  obtain ⟨l,h⟩ := s.free_row (!d)
  rcases bool_two l f with rfl | rfl
  · have sub : U ⊆ ySide T l := by
      intro j hj
      exact (mem_union.mp (s.either_x d hj)).elim (fun e => s.x_to_y free e)
        (fun e => s.x_to_y h e)
    have := (card_le_card sub).trans (s.ycap _)
    have := s.size
    omega
  · exact h

/-- A blocked corner identifies both free ones. -/
theorem alternatives (hb : (B d f).Nonempty) :
    B d (!f) = ∅ ∧ B (!d) f = ∅ ∧ (B (!d) (!f)).Nonempty := by
  obtain ⟨l,h⟩ := s.free_row d
  rcases bool_two l f with rfl | rfl
  · exact (hb.ne_empty h).elim
  · have h' := s.opposite h
    rw [Bool.not_not] at h'
    exact ⟨h,h',s.one_free h'⟩

theorem sole (hb : (B d f).Nonempty) (sub : B d f ⊆ {j}) :
    ∀ g, j ∈ ySide T g := by
  obtain ⟨k,hk⟩ := hb
  have kj := mem_singleton.mp (sub hk)
  subst k
  have he := (s.alternatives ⟨j,hk⟩).1
  intro g
  refine mem_y.mpr ⟨d,s.release d j (s.blockers d f hk) ?_ g⟩
  intro l
  rcases bool_two l f with rfl | rfl
  · exact sub
  · rw [he]
    exact empty_subset _

theorem two_blockers (six : 6 ≤ U.card) (hb : (B d f).Nonempty) :
    1 < (B d f).card := by
  by_contra! few
  obtain ⟨j,hj⟩ := hb
  have sole := s.sole ⟨j,hj⟩ (show B d f ⊆ {j} from
    fun k hk => mem_singleton.mpr (card_le_one.mp few k hk j hj))
  have overlap : 0 < (ySide T false ∩ ySide T true).card :=
    card_pos.mpr ⟨j,mem_inter.mpr ⟨sole false,sole true⟩⟩
  have eq := card_union_add_card_inter (ySide T false) (ySide T true)
  have le : U.card ≤ (ySide T false ∪ ySide T true).card := card_le_card (s.either_y false)
  have := s.ycap true
  have := s.ycap false
  omega

end Square
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Choose -/

/-!
Preserve both choices of the first letter after retaining the
distinguishing column h and one blocker g of the opposite corner.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states
variable {β : Type} [DecidableEq β]

def Survives (T : Bool → Bool → Finset β) (h g : β) : Prop :=
  ∀ d, ∃ j ∈ xSide T d, j ≠ h ∧ j ≠ g

namespace Square
variable {U : Finset β} {T B : Bool → Bool → Finset β}
  {h g k : β} {d f : Bool} (s : Square U T B)

theorem lost (bad : ¬ Survives T h g) :
    ∃ d, xSide T d ⊆ {h,g} := by
  unfold Survives at bad
  push Not at bad
  obtain ⟨d,hd⟩ := bad
  refine ⟨d,?_⟩
  intro j hj
  by_cases e : j = h
  · exact mem_insert.mpr (.inl e)
  · exact mem_insert.mpr (.inr (mem_singleton.mpr (hd j hj e)))

include s

theorem six_keep (six : 6 ≤ U.card) (h g : β) : Survives T h g := by
  by_contra bad
  obtain ⟨d,hd⟩ := lost bad
  have := s.min_x d
  have lt := (card_le_card hd).trans (card_insert_le _ _)
  rw [card_singleton] at lt
  omega

theorem bad_unique (hg : ¬ Survives T h g) (hk : ¬ Survives T h k) :
    g = k := by
  by_contra gk
  obtain ⟨d,hd⟩ := lost hg
  obtain ⟨l,hl⟩ := lost hk
  have := s.size
  rcases bool_two l d with rfl | rfl
  · have one : xSide T l ⊆ {h} := by
      intro j hj
      rcases mem_insert.mp (hd hj) with e | e
      · exact mem_singleton.mpr e
      rcases mem_insert.mp (hl hj) with f | f
      · exact mem_singleton.mpr f
      exact (gk ((mem_singleton.mp e).symm.trans (mem_singleton.mp f))).elim
    have le := card_le_card one
    rw [card_singleton] at le
    have := s.min_x l
    omega
  · have le := (card_le_card (s.either_x d)).trans (card_union_le _ _)
    have h₁ := (card_le_card hd).trans (card_insert_le _ _)
    have h₂ := (card_le_card hl).trans (card_insert_le _ _)
    rw [card_singleton] at h₁ h₂
    omega

theorem sole_keep (hb : (B d f).Nonempty) (sub : B d f ⊆ {g}) (h : β) :
    Survives T h g := by
  by_contra bad
  obtain ⟨l,hl⟩ := lost bad
  obtain ⟨m,hm⟩ := s.free_row (!l)
  have incl : U ⊆ insert h (ySide T m) := by
    intro j hj
    rcases mem_union.mp (s.either_x l hj) with jl | jl
    · rcases mem_insert.mp (hl jl) with e | e
      · exact mem_insert.mpr (.inl e)
      · rw [mem_singleton.mp e]
        exact mem_insert_of_mem (s.sole hb sub m)
    · exact mem_insert_of_mem (s.x_to_y hm jl)
  have := s.size
  have := s.ycap m
  have := (card_le_card incl).trans (card_insert_le _ _)
  omega

theorem keep (hb : (B d f).Nonempty) (h : β) :
    ∃ g ∈ B d f, Survives T h g := by
  by_contra! hbad
  obtain ⟨g,hg⟩ := hb
  have sub : B d f ⊆ {g} := fun k hk =>
    mem_singleton.mpr (s.bad_unique (hbad k hk) (hbad g hg))
  exact hbad g hg (s.sole_keep ⟨g,hg⟩ sub h)

theorem pair (hb : h ∈ B d f) :
    ∃ g ∈ B (!d) (!f), Survives T h g :=
  s.keep (s.alternatives ⟨h,hb⟩).2.2 h

end Square
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Events -/

/-!
Realize the abstract omission count with actual displays.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states
namespace Corner

variable {α β : Type} [DecidableEq α] [DecidableEq β]
  {X : Finset α} {C : Finset β} {M : β → α → Fin 4}
  {i j g : β} {x y : α} {a b : Fin 4} {d f : Bool} (p : Corner X C M i x y a b)

noncomputable def hits (p : Corner X C M i x y a b) (d f : Bool) : Finset β := by
  classical
  exact (C.erase i).filter fun l => Exposes X (C.erase l) M (p.cut d f)

noncomputable def blocks (p : Corner X C M i x y a b) (d f : Bool) : Finset β := by
  classical
  exact (C.erase i).filter fun l => ¬ Clear X (M l) (p.cut d f)

theorem mem_hits : j ∈ p.hits d f ↔ j ∈ C.erase i ∧ Exposes X (C.erase j) M (p.cut d f) := by
  classical
  exact mem_filter

theorem mem_blocks : j ∈ p.blocks d f ↔ j ∈ C.erase i ∧ ¬ Clear X (M j) (p.cut d f) := by
  classical
  exact mem_filter

omit [DecidableEq β] in
theorem pivot_clear (d f : Bool) : Clear X (M i) (p.cut d f) := by
  intro u hu v hv e ne
  exfalso
  apply ne
  rcases p.base.parts u hu with rfl | rfl | ua | ub
  · rw [p.base.sx v hv _ hu e.symm rfl]
  · rw [p.base.sy v hv _ hu e.symm rfl]
  · exact ((p.cut_sep _ _ u hu).1 ua).trans ((p.cut_sep _ _ v hv).1 (e.symm.trans ua)).symm
  · exact ((p.cut_sep _ _ u hu).2 ub).trans ((p.cut_sep _ _ v hv).2 (e.symm.trans ub)).symm

theorem clear_of (hj : j ∈ C) (h : j ∉ p.blocks d f) :
    Clear X (M j) (p.cut d f) := by
  by_cases ji : j = i
  · subst j
    exact p.pivot_clear d f
  exact Classical.byContradiction fun ne => h (p.mem_blocks.mpr ⟨mem_erase.mpr ⟨ji,hj⟩,ne⟩)

theorem counts (h : First X C M) (full : Full X C) :
    Square (C.erase i) p.hits p.blocks := by
  have cap (u : α) (hu : u ∈ X) (su : SparseState X (M i) (M i u)) (e : Bool)
      (J : Finset β) (allow : ∀ l ∈ J, ∃ d f, l ∈ p.hits d f ∧ p.cut d f u = e) :
      J.card ≤ 3 := by
    let r := if e then a else b
    have ns : ¬ SparseState X (M i) r := by
      cases e
      · exact p.base.nb
      · exact p.base.na
    obtain ⟨v,hv,_,_,ve,_,_⟩ := nonsparse_pair ns
    have inside : J ⊆ C.erase i := by
      intro l hl
      obtain ⟨_,_,hit,_⟩ := allow l hl
      exact (p.mem_hits.mp hit).1
    refine merger_bound_of_full_arity h p.hi hu (fun w hw eq => su w hw u hu eq rfl)
      (mem_image.mpr ⟨v,hv,ve⟩) (fun eq => ns (eq.symm ▸ su)) inside ?_ full
    intro l hl
    obtain ⟨d,f,hit,val⟩ := allow l hl
    exact (p.mem_hits.mp hit).2.merge (p.cut_sep d f) p.base.ab p.base.other_sparse val
  refine ⟨?_,fun _ _ _ hit => (p.mem_hits.mp hit).1,?_,?_,?_,
    fun _ _ _ b => (p.mem_blocks.mp b).1,?_,?_,?_⟩
  · have := card_erase_add_one p.hi
    have := h.size
    omega
  · intro l hl
    obtain ⟨li,hl'⟩ := mem_erase.mp hl
    obtain ⟨d,f,ex⟩ := p.some_cut (mem_erase.mpr ⟨li.symm,p.hi⟩) (h.erase hl')
    exact ⟨d,f,p.mem_hits.mpr ⟨hl,ex⟩⟩
  · intro d
    refine cap x p.base.hx p.base.sx d _ ?_
    intro l hl
    obtain ⟨f,hit⟩ := Square.mem_x.mp hl
    exact ⟨d,f,hit,p.cut_x _ _⟩
  · intro f
    refine cap y p.base.hy p.base.sy f _ ?_
    intro l hl
    obtain ⟨d,hit⟩ := Square.mem_y.mp hl
    exact ⟨d,f,hit,p.cut_y _ _⟩
  · intro d f l hl k hk
    obtain ⟨hk,no⟩ := p.mem_blocks.mp hk
    refine mem_singleton.mpr (Classical.byContradiction fun kl => no ?_)
    exact (p.mem_hits.mp hl).2.clear (mem_erase.mpr ⟨kl,(mem_erase.mp hk).2⟩)
  · intro d l hl guard f
    refine p.mem_hits.mpr ⟨hl,p.both h (erase_subset _ _) ?_ f⟩
    intro k hk g
    obtain ⟨kl,hk⟩ := mem_erase.mp hk
    exact p.clear_of hk (fun b => kl (mem_singleton.mp (guard g b)))
  · intro d
    by_contra! none
    have all (k) (hk : k ∈ C) (g) : Clear X (M k) (p.cut d g) :=
      p.clear_of hk (by simp [none g])
    obtain ⟨H,_,nc,disp⟩ := p.both h (Subset.refl _) all false
    exact h.bad ⟨H,nc,disp⟩

theorem clear_exists_x (s : Square (C.erase i) p.hits p.blocks)
    (hj : j ∈ C.erase i) (d : Bool) : ∃ f, Clear X (M j) (p.cut d f) := by
  obtain ⟨f,hf⟩ := s.free_row d
  exact ⟨f,p.clear_of (mem_erase.mp hj).2 (by simp [hf])⟩

theorem clear_exists_y (s : Square (C.erase i) p.hits p.blocks)
    (hj : j ∈ C.erase i) (f : Bool) : ∃ d, Clear X (M j) (p.cut d f) := by
  obtain ⟨m,hm⟩ := s.free_row true
  rcases bool_two f m with rfl | rfl
  · exact ⟨true,p.clear_of (mem_erase.mp hj).2 (by simp [hm])⟩
  · exact ⟨!true,p.clear_of (mem_erase.mp hj).2 (by rw [s.opposite hm]; exact notMem_empty _)⟩

theorem triple (s : Square (C.erase i) p.hits p.blocks)
    (hj : j ∈ C) (hg : g ∈ C) (survive : Survives p.hits j g)
    (free : p.blocks d f = ∅) :
    Exposes X {i,j,g} M (p.cut d f) := by
  obtain ⟨l,hl,lj,lg⟩ := survive d
  obtain ⟨hl,ex⟩ := p.mem_hits.mp (s.promote free hl)
  have li := (mem_erase.mp hl).1
  exact ex.subcolumns (insert_subset (mem_erase.mpr ⟨li.symm,p.hi⟩)
    (insert_subset (mem_erase.mpr ⟨lj.symm,hj⟩)
      (singleton_subset_iff.mpr (mem_erase.mpr ⟨lg.symm,hg⟩))))

end Corner
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Changes -/

/-!
Turning either letter in a blocked placement gives a clear cut.
Every pair of crossing states must therefore contain the state at
each of x and y. This determines all possible blockers.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {c : α → Fin 4} {u v : Fin 4}
  {s t : α → Bool} {x y : α}

theorem Clear.constant (hc : Clear X c s) (hu : Bridge.Divides X s c u)
    {r l : α} (hr : r ∈ X) (hl : l ∈ X) (e : c r = c l) (ne : c r ≠ u) :
    s r = s l := by
  obtain ⟨p,hp,q,hq,pu,qu,diff⟩ := hu
  exact hc p hp q hq (pu.trans qu.symm) diff r hr l hl e (fun k => ne (k.trans pu))

theorem Clear.unique (hc : Clear X c s) (hu : Bridge.Divides X s c u)
    (hv : Bridge.Divides X s c v) : u = v := by
  obtain ⟨p,hp,q,hq,pv,qv,diff⟩ := hv
  by_contra ne
  exact diff (hc.constant hu hp hq (pv.trans qv.symm) (fun e => ne (e.symm.trans pv)))

theorem unclear (hc : ¬ Clear X c s) :
    ∃ u v, u ≠ v ∧ Bridge.Divides X s c u ∧ Bridge.Divides X s c v := by
  unfold Clear at hc
  push Not at hc
  obtain ⟨r,hr,l,hl,eq,diff,p,hp,q,hq,pq,pr,ne⟩ := hc
  exact ⟨c r,c p,pr.symm,⟨r,hr,l,hl,rfl,eq.symm,diff⟩,⟨p,hp,q,hq,rfl,pq.symm,ne⟩⟩

theorem Bridge.Divides.change (hu : Bridge.Divides X s c u)
    (off : ∀ l, l ≠ x → s l = t l) (ne : c x ≠ u) : Bridge.Divides X t c u := by
  obtain ⟨p,hp,q,hq,pu,qu,diff⟩ := hu
  have px : p ≠ x := fun e => ne ((congrArg c e).symm.trans pu)
  have qx : q ≠ x := fun e => ne ((congrArg c e).symm.trans qu)
  exact ⟨p,hp,q,hq,pu,qu,by rw [← off p px,← off q qx]; exact diff⟩

theorem Clear.touch (hc : Clear X c t) (off : ∀ l, l ≠ x → s l = t l)
    (ne : u ≠ v) (hu : Bridge.Divides X s c u) (hv : Bridge.Divides X s c v) :
    c x = u ∨ c x = v := by
  by_contra! h
  exact ne (hc.unique (hu.change off h.1) (hv.change off h.2))

theorem Bridge.Divides.off (h : Bridge.Divides X s c (c x)) :
    ∃ z ∈ X, c z = c x ∧ s z ≠ s x := by
  obtain ⟨u,hu,v,hv,ux,vx,ne⟩ := h
  by_cases e : s u = s x
  · exact ⟨v,hv,vx,fun f => ne (e.trans f.symm)⟩
  exact ⟨u,hu,ux,e⟩

def paint (a b : Fin 4) (d : Bool) : Fin 4 := if d then a else b

namespace Corner
variable [DecidableEq α] [DecidableEq β] {C : Finset β} {M : β → α → Fin 4}
  {i j : β} {a b : Fin 4} {d f : Bool} (p : Corner X C M i x y a b)

omit [DecidableEq β] in
theorem same_minus_x {z : α} (zx : z ≠ x) (d f g) : p.cut d f z = p.cut g f z := by
  simp [cut,zx]

omit [DecidableEq β] in
theorem real {z : α} (hz : z ∈ X) (zx : z ≠ x) (zy : z ≠ y) (d f) :
    M i z = paint a b (p.cut d f z) := by
  rcases p.base.parts z hz with e | e | e | e
  · exact (zx e).elim
  · exact (zy e).elim
  · rw [(p.cut_sep _ _ z hz).1 e]
    exact e
  · rw [(p.cut_sep _ _ z hz).2 e]
    exact e

theorem turns (s : Square (C.erase i) p.hits p.blocks) (hb : j ∈ p.blocks d f) :
    Clear X (M j) (p.cut d (!f)) ∧ Clear X (M j) (p.cut (!d) f) := by
  have hj := (mem_erase.mp (p.mem_blocks.mp hb).1).2
  obtain ⟨l,r,_⟩ := s.alternatives ⟨j,hb⟩
  exact ⟨p.clear_of hj (by simp [l]),p.clear_of hj (by simp [r])⟩

theorem touch (s : Square (C.erase i) p.hits p.blocks) (hb : j ∈ p.blocks d f) :
    Bridge.Divides X (p.cut d f) (M j) (M j x) ∧
    Bridge.Divides X (p.cut d f) (M j) (M j y) := by
  obtain ⟨u,v,ne,hu,hv⟩ := unclear (p.mem_blocks.mp hb).2
  obtain ⟨l,r⟩ := p.turns s hb
  have hx' := r.touch (x := x) (fun _ ex => p.same_minus_x ex _ _ _) ne hu hv
  have hy' := l.touch (x := y) (fun _ ey => p.same_off ey _ _ _) ne hu hv
  constructor
  · rcases hx' with e | e
    · rwa [e]
    · rwa [e]
  · rcases hy' with e | e
    · rwa [e]
    · rwa [e]

theorem plain (s : Square (C.erase i) p.hits p.blocks) (hb : j ∈ p.blocks d f)
    (ne : M j x ≠ M j y) :
    Directed X (M i) (M j) x y (paint a b (!d)) (paint a b (!f)) ∧
    ∀ z ∈ X, ∀ w ∈ X, z ≠ x → z ≠ y → w ≠ x → w ≠ y →
      M j z = M j w → M i z = M i w := by
  obtain ⟨l,r⟩ := p.turns s hb
  obtain ⟨hx,hy⟩ := p.touch s hb
  have xl := hx.change (x := y) (t := p.cut d (!f)) (fun _ e => p.same_off e _ _ _) ne.symm
  have yr := hy.change (x := x) (t := p.cut (!d) f) (fun _ e => p.same_minus_x e _ _ _) ne
  have ox (z) (hz : z ∈ X) (zx : z ≠ x) (zy : z ≠ y) (e : M j z = M j x) :
      M i z = paint a b (!d) := by
    have eq := r.constant yr p.base.hx hz e.symm ne
    rw [p.real hz zx zy (!d) f,← eq,p.cut_x]
  have oy (z) (hz : z ∈ X) (zx : z ≠ x) (zy : z ≠ y) (e : M j z = M j y) :
      M i z = paint a b (!f) := by
    have eq := l.constant xl p.base.hy hz e.symm ne.symm
    rw [p.real hz zx zy d (!f),← eq,p.cut_y]
  refine ⟨⟨ne,?_,?_,ox,oy⟩,?_⟩
  · obtain ⟨z,hz,e,diff⟩ := hx.off
    exact ⟨z,hz,e,ox z hz (fun h => diff (congrArg _ h))
      (fun h => ne (e.symm.trans (congrArg _ h))) e⟩
  · obtain ⟨z,hz,e,diff⟩ := hy.off
    exact ⟨z,hz,e,oy z hz (fun h => ne ((congrArg _ h).symm.trans e))
      (fun h => diff (congrArg _ h)) e⟩
  · intro z hz w hw zx zy wx wy eq
    by_cases tx : M j z = M j x
    · exact (ox _ hz zx zy tx).trans (ox _ hw wx wy (eq.symm.trans tx)).symm
    rw [p.real hz zx zy d (!f),p.real hw wx wy d (!f),l.constant xl hz hw eq tx]

end Corner
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Spanning -/

/-!
The second type of blocker, and choice of a first distinguishing
column with its x-state reaching side a.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

def Confined {α : Type} (X : Finset α) (c e : α → Fin 4) (x y : α) (v : Fin 4) : Prop :=
  ∀ z ∈ X, ∀ w ∈ X, z ≠ x → z ≠ y → w ≠ x → w ≠ y →
    e z = e w → e z ≠ v → c z = c w

variable {α β : Type} [DecidableEq α] [DecidableEq β] {X : Finset α}
  {C : Finset β} {M : β → α → Fin 4}
  {i j : β} {a b : Fin 4} {x y : α} {d f : Bool}

namespace Corner
variable (p : Corner X C M i x y a b)

theorem span (s : Square (C.erase i) p.hits p.blocks)
    (hb : j ∈ p.blocks d f) (eq : M j x = M j y) :
    d ≠ f ∧ ∃ v, Along X (M i) (M j) x y a b v ∧ Confined X (M i) (M j) x y v := by
  obtain ⟨l,r⟩ := p.turns s hb
  obtain ⟨u,v,ne,hu,hv⟩ := unclear (p.mem_blocks.mp hb).2
  obtain ⟨w,diff,hw⟩ : ∃ w, M j x ≠ w ∧ Bridge.Divides X (p.cut d f) (M j) w := by
    by_cases h : M j x = u
    · exact ⟨v,h ▸ ne,hv⟩
    exact ⟨u,h,hu⟩
  have wr := hw.change (x := x) (t := p.cut (!d) f) (fun _ ex => p.same_minus_x ex _ _ _) diff
  have wl := hw.change (x := y) (t := p.cut d (!f)) (fun _ ey => p.same_off ey _ _ _)
    (fun e => diff (eq.trans e))
  have df := l.constant wl p.base.hx p.base.hy eq diff
  rw [p.cut_x,p.cut_y] at df
  have real (z) (hz : z ∈ X) (ez : M j z = w) :
      M i z = paint a b (p.cut d f z) := by
    have zx : z ≠ x := fun e => diff ((congrArg (M j) e).symm.trans ez)
    have zy : z ≠ y := fun e => diff (eq.trans ((congrArg (M j) e).symm.trans ez))
    exact p.real hz zx zy d f
  obtain ⟨z,hz,t,ht,ze,te,zt⟩ := hw
  have reach (q : Bool) : Reaches X (M i) (M j) w (paint a b q) := by
    have choice : ∀ l m q : Bool, l ≠ m → l = q ∨ m = q := by decide
    rcases choice _ _ q zt with h | h
    · exact ⟨z,hz,ze,by rw [real z hz ze,h]⟩
    · exact ⟨t,ht,te,by rw [real t ht te,h]⟩
  refine ⟨by rw [df]; simp,w,⟨eq,diff.symm,reach true,reach false,?_⟩,?_⟩
  · intro l' hl' lx ly ex
    have left := l.constant wl p.base.hx hl' ex.symm diff
    have right := r.constant wr p.base.hx hl' ex.symm diff
    rw [p.cut_x,p.same_off ly d (!f) f] at left
    rw [p.cut_x,p.same_minus_x lx (!d) f d] at right
    have := left.trans right.symm
    simp at this
  · intro z hz t ht zx zy tx ty et off
    rw [p.real hz zx zy d (!f),p.real ht tx ty d (!f),l.constant wl hz ht et off]

include p in
theorem joins (h : First X C M) :
    ∃ j ∈ C.erase i, M j x ≠ M j y ∧
      ∃ u ∈ X, u ≠ x ∧ u ≠ y ∧ M j u = M j x := by
  obtain ⟨z,hz,_,_,za,_,_⟩ := nonsparse_pair p.base.na
  have zx : z ≠ x := fun e => p.base.na ((congrArg (M i) e).symm.trans za ▸ p.base.sx)
  have zy : z ≠ y := fun e => p.base.na ((congrArg (M i) e).symm.trans za ▸ p.base.sy)
  obtain ⟨j,hj,r,hr,u,hu,rx,ux,ru,ne⟩ :=
    h.cross_avoiding (s := fun w => decide (w = x)) p.base.hy p.base.hx hz p.base.ne zy
      (by simp) (by simp [zx])
  have : r = x := of_decide_eq_true rx
  subst r
  have ux' : u ≠ x := by simpa using ux
  have ji : j ≠ i := by
    intro e
    subst j
    exact ux' (p.base.sx u hu x p.base.hx ru.symm rfl)
  exact ⟨j,mem_erase.mpr ⟨ji,hj⟩,ne,u,hu,ux',fun e => ne (ru.trans (congrArg _ e)),ru.symm⟩

theorem guard (hj : j ∈ C.erase i) (ne : M j x ≠ M j y)
    {u : α} (hu : u ∈ X) (ju : M j u = M j x) (ua : M i u = a) :
    ∃ f, j ∈ p.blocks false f := by
  have ny := p.priv j (mem_erase.mp hj).2 (mem_erase.mp hj).1
  obtain ⟨r,hr,t,ht,ry,ty,rt⟩ := nonsparse_pair ny
  obtain ⟨z,hz,zy,jz⟩ : ∃ z ∈ X, z ≠ y ∧ M j z = M j y := by
    by_cases e : r = y
    · exact ⟨t,ht,fun k => rt (e.trans k.symm),ty⟩
    exact ⟨r,hr,e,ry⟩
  let f := !(p.cut false false z)
  refine ⟨f,p.mem_blocks.mpr ⟨hj,?_⟩⟩
  intro hc
  have xcut : Bridge.Divides X (p.cut false f) (M j) (M j x) :=
    ⟨x,p.base.hx,u,hu,rfl,ju,by simp [(p.cut_sep false f u hu).1 ua]⟩
  have eq := hc.constant xcut p.base.hy hz jz.symm ne.symm
  rw [p.cut_y,p.same_off zy false f false] at eq
  simp [f] at eq

theorem distinct (s : Square (C.erase i) p.hits p.blocks)
    (hb : j ∈ p.blocks false f) (ne : M j x ≠ M j y) :
    j ∉ p.blocks true (!f) := by
  intro hb'
  obtain ⟨D,_⟩ := p.plain s hb ne
  obtain ⟨E,_⟩ := p.plain s hb' ne
  obtain ⟨z,hz,ze,zb⟩ := E.rx
  have zb' : M i z = b := zb
  have zx : z ≠ x := fun e => p.base.nb ((congrArg (M i) e).symm.trans zb' ▸ p.base.sx)
  have zy : z ≠ y := fun e => p.base.nb ((congrArg (M i) e).symm.trans zb' ▸ p.base.sy)
  have za : M i z = a := D.onlyX _ hz zx zy ze
  exact p.base.ab (za.symm.trans zb')

end Corner

theorem First.guarded_corner (h : First X C M) (hc : C.card < X.card) :
    ∃ i x y a b, ∃ p : Corner X C M i x y a b,
      ∃ j f, j ∈ p.blocks false f ∧ M j x ≠ M j y := by
  obtain ⟨i,x,y,a,b,p⟩ := h.corner hc
  obtain ⟨j,hj,ne,u,hu,ux,uy,e⟩ := p.joins h
  rcases ((p.base.parts u hu).resolve_left ux).resolve_left uy with ua | ub
  · obtain ⟨f,hf⟩ := p.guard hj ne hu e ua
    exact ⟨i,x,y,a,b,p,j,f,hf,ne⟩
  · obtain ⟨f,hf⟩ := p.flip.guard hj ne hu e ub
    exact ⟨i,x,y,b,a,p.flip,j,f,hf,ne⟩

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Separate -/

/-!
Two separating cuts suffice to exclude an extra row in either
of the mixed configurations. There is no need to reason about
the geometry of intersecting subtrees.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {H G : α → Fin 4} {D : Set (α → Bool)}
  {s t : α → Bool} {x y v w : α} {c : Fin 4}

/-- There cannot be a three-edge walk from the H-state of x to the
specified G-state, through other states than G x and H y. -/
def Distant (X : Finset α) (H G : α → Fin 4) (x y : α) (c : Fin 4) : Prop :=
  ∀ p ∈ X, ∀ q ∈ X, ∀ r ∈ X, H p = H x → G q = c →
    G p ≠ G x → H q ≠ H y → G r = G p → H r = H q → False

theorem Distant.miss (h : Distant X H G x y c) (hne : H x ≠ H y) (gne : c ≠ G x)
    {p : α} (hp : p ∈ X) (e : H p = H x) (g : G p = c) : False :=
  h p hp p hp p hp e g (fun z => gne (g.symm.trans z)) (fun z => hne (e.symm.trans z)) rfl rfl

theorem Noncross.uniform (h : Noncross X s t) (hx : x ∈ X) (hy : y ∈ X)
    (hv : v ∈ X) (hw : w ∈ X) (same : s x = s y)
    (xv : s x ≠ s v) (xw : s x ≠ s w) (tx : t x = true) (ty : t y = false) :
    t v = t w := by
  have opp : ∀ a b : Bool, a ≠ b → b = !a := by decide
  exact h.opposite_eq (b := s x) (mem_filter.mpr ⟨hx,rfl⟩)
    (mem_filter.mpr ⟨hy,same.symm⟩) tx ty (mem_filter.mpr ⟨hv,opp _ _ xv⟩)
    (mem_filter.mpr ⟨hw,opp _ _ xw⟩)

theorem distant_of_mixed
    (hs : s ∈ D) (nc : ∀ r ∈ D, ∀ t ∈ D, Noncross X r t)
    (hd : Bridge.Displays X D H) (gd : Bridge.Displays X D G)
    (hx : x ∈ X) (hy : y ∈ X) (hv : v ∈ X) (hw : w ∈ X)
    (xy : s x = s y) (xv : s x ≠ s v) (xw : s x ≠ s w)
    (side : ∃ z ∈ X, G z = c ∧ s z = s x)
    (hne : H x ≠ H y) (hv' : H v = H y) (gne : G x ≠ c)
    (other : (G y = c ∧ G w = G x) ∨ (G y = G x ∧ G w = c)) :
    Distant X H G x y c := by
  intro p hp q hq r hr px qc pg qh rg rh
  obtain ⟨l,hl,L⟩ := hd _ _ hne
  obtain ⟨m,hm,R⟩ := gd _ _ gne
  have lx := (L x hx).1 rfl
  have ly := (L y hy).2 rfl
  have lv := (L v hv).2 hv'
  have lw := ((nc _ hs _ hl).uniform hx hy hv hw xy xv xw lx ly).symm.trans lv
  have mx := (R x hx).1 rfl
  have mq := (R q hq).2 qc
  obtain ⟨z,hz,zc,zx⟩ := side
  have mv := (nc _ hs _ hm).uniform hx hz hv hw zx.symm xv xw mx ((R z hz).2 zc)
  have div : Bridge.Divides X l G (G x) := by
    rcases other with ⟨_,e⟩ | ⟨e,_⟩
    · exact ⟨x,hx,w,hw,rfl,e,by simp [lx,lw]⟩
    · exact ⟨x,hx,y,hy,rfl,e,by simp [lx,ly]⟩
  have myv : m y ≠ m v := by
    rw [mv]
    rcases other with ⟨ey,ew⟩ | ⟨ey,ew⟩
    · simp [(R y hy).2 ey,(R w hw).1 ew]
    · simp [(R y hy).1 ey,(R w hw).2 ew]
  have div' : Bridge.Divides X m H (H y) := ⟨y,hy,v,hv,rfl,hv',myv⟩
  have lr := (Bridge.same nc gd hl div hp hr rg.symm pg).symm.trans ((L p hp).1 px)
  have mr := (Bridge.same nc hd hm div' hq hr rh.symm qh).symm.trans mq
  cases e : m y
  · have ev : m v = true := by cases e' : m v <;> first | rfl | exact (myv (e.trans e'.symm)).elim
    exact nc l hl m hm x hx r hr v hv y hy lx lr lv ly mx mr ev e
  · have ev : m v = false := by cases e' : m v <;> first | rfl | exact (myv (e.trans e'.symm)).elim
    exact nc l hl m hm x hx r hr y hy v hv lx lr ly lv mx mr e ev

/-- In the same-side case a G-state confined to this side cannot
contain both a member of H x and a member of H y. -/
theorem apart_of_parallel {p q : α}
    (hs : s ∈ D) (nc : ∀ r ∈ D, ∀ t ∈ D, Noncross X r t)
    (hd : Bridge.Displays X D H) (gd : Bridge.Displays X D G)
    (hx : x ∈ X) (hy : y ∈ X) (hp : p ∈ X) (hq : q ∈ X) (hv : v ∈ X)
    (xp : s x = s p) (xy : s x ≠ s y) (xv : s x ≠ s v)
    (hne : H x ≠ H y) (ph : H p = H x) (qh : H q = H y)
    (gx : G x ≠ G p) (gv : G v = G x) : G p ≠ G q := by
  intro gpq
  obtain ⟨l,hl,L⟩ := hd _ _ hne
  obtain ⟨m,hm,R⟩ := gd _ _ gx
  have mx := (R x hx).1 rfl
  have mp := (R p hp).2 rfl
  have my := ((nc _ hs _ hm).uniform hx hp hy hv xp xy xv mx mp).trans ((R v hv).1 gv)
  exact nc l hl m hm x hx p hp y hy q hq
    ((L x hx).1 rfl) ((L p hp).1 ph) ((L y hy).2 rfl) ((L q hq).2 qh)
    mx mp my ((R q hq).2 gpq.symm)

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Chart -/

/-!
A six-row chart. The indices are a,b,c,d,x,y. The three arrays
describe the three configurations up to relabelling of states.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

def ipat : Fin 6 → Fin 4 := ![0,1,0,1,2,3]

def hpat (n : Fin 3) : Fin 6 → Fin 4 :=
  if n = 2 then ![0,2,1,3,0,1] else ![0,1,2,3,0,1]

def gpat (n : Fin 3) : Fin 6 → Fin 4 :=
  if n = 0 then ![2,3,1,0,0,1] else if n = 1 then ![2,3,1,1,0,0] else ![2,0,3,1,0,1]

structure FourColours (a b c d : Fin 4) : Prop where
  ab : a ≠ b
  ac : a ≠ c
  ad : a ≠ d
  bc : b ≠ c
  bd : b ≠ d
  cd : c ≠ d

theorem FourColours.all {a b c d : Fin 4} (h : FourColours a b c d) (e : Fin 4) :
    e = a ∨ e = b ∨ e = c ∨ e = d :=
  Bridge.four a b c d h.ab h.ac h.ad h.bc h.bd h.cd e

theorem FourColours.inj {a b c d : Fin 4} (h : FourColours a b c d) :
    Function.Injective ![a,b,c,d] := by
  intro u v
  fin_cases u <;> fin_cases v <;>
    simp [h.ab,h.ac,h.ad,h.bc,h.bd,h.cd,Ne.symm h.ab,Ne.symm h.ac,Ne.symm h.ad,
          Ne.symm h.bc,Ne.symm h.bd,Ne.symm h.cd]

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4}
  {a b : Fin 4} {x y : α} {C : Finset β} {M : β → α → Fin 4} {i : β}

def Reads (I : α → Fin 4) (r : Fin 6 → α) (pat : Fin 6 → Fin 4) : Prop :=
  ∃ e : Fin 4 → Fin 4, Function.Injective e ∧ ∀ t, I (r t) = e (pat t)

theorem Reads.rel {r : Fin 6 → α} {pat : Fin 6 → Fin 4} (h : Reads I r pat) (s t) :
    I (r s) = I (r t) ↔ pat s = pat t := by
  obtain ⟨e,inj,eq⟩ := h
  rw [eq,eq,inj.eq_iff]

structure Chart (X : Finset α) (I H G : α → Fin 4) (n : Fin 3) (r : Fin 6 → α) : Prop where
  live : ∀ t, r t ∈ X
  all : ∀ z ∈ X, ∃ t, I z = I (r t) ∧ H z = H (r t) ∧ G z = G (r t)
  iread : Reads I r ipat
  hread : Reads H r (hpat n)
  gread : Reads G r (gpat n)

def HasChart (X : Finset α) (I H G : α → Fin 4) : Prop :=
  ∃ n r, Chart X I H G n r

namespace Pivot
variable {u v w z : α} (p : Pivot X C M i x y a b)

include p

theorem away_a (ua : M i u = a) : u ≠ x ∧ u ≠ y :=
  ⟨fun e => p.na ((congrArg (M i) e).symm.trans ua ▸ p.sx),
   fun e => p.na ((congrArg (M i) e).symm.trans ua ▸ p.sy)⟩

theorem away_b (vb : M i v = b) : v ≠ x ∧ v ≠ y := p.flip.away_a vb

theorem line (hu : u ∈ X) (hv : v ∈ X) (hw : w ∈ X) (hz : z ∈ X) :
    ∀ t, (![u,v,w,z,x,y] : Fin 6 → α) t ∈ X := by
  intro t
  fin_cases t
  · exact hu
  · exact hv
  · exact hw
  · exact hz
  · exact p.hx
  · exact p.hy

theorem iread (ua : M i u = a) (vb : M i v = b) (wa : M i w = a) (zb : M i z = b) :
    Reads (M i) ![u,v,w,z,x,y] ipat := by
  have four : FourColours a b (M i x) (M i y) := by
    refine ⟨p.ab,fun e => p.na (e.symm ▸ p.sx),fun e => p.na (e.symm ▸ p.sy),
      fun e => p.nb (e.symm ▸ p.sx),fun e => p.nb (e.symm ▸ p.sy),?_⟩
    exact fun e => p.ne (p.sy x p.hx y p.hy e rfl)
  refine ⟨_,four.inj,?_⟩
  intro t
  fin_cases t
  · exact ua
  · exact vb
  · exact wa
  · exact zb
  · rfl
  · rfl

theorem fill (ua : M i u = a) (vb : M i v = b) (wa : M i w = a) (zb : M i z = b)
    (left : ∀ t ∈ X, M i t = a →
      H t = H u ∧ G t = G u ∨ H t = H w ∧ G t = G w)
    (right : ∀ t ∈ X, M i t = b →
      H t = H v ∧ G t = G v ∨ H t = H z ∧ G t = G z) :
    ∀ t ∈ X, ∃ l, M i t = M i ((![u,v,w,z,x,y] : Fin 6 → α) l) ∧
                   H t = H (![u,v,w,z,x,y] l) ∧ G t = G (![u,v,w,z,x,y] l) := by
  intro t ht
  rcases p.parts t ht with e | e | e | e
  · exact ⟨4,congrArg _ e,congrArg _ e,congrArg _ e⟩
  · exact ⟨5,congrArg _ e,congrArg _ e,congrArg _ e⟩
  · rcases left t ht e with h | h
    · exact ⟨0,e.trans ua.symm,h⟩
    · exact ⟨2,e.trans wa.symm,h⟩
  · rcases right t ht e with h | h
    · exact ⟨1,e.trans vb.symm,h⟩
    · exact ⟨3,e.trans zb.symm,h⟩

end Pivot
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Traces -/

/-!
Two special labels r,s. The designated label on A is u and the one
on B is v. All other labels are confined to just one of these sides.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

def NoSpan {α : Type} (X : Finset α) (I H : α → Fin 4) (x y : α) : Prop :=
  ∀ z ∈ X, ∀ w ∈ X, z ≠ x → z ≠ y → w ≠ x → w ≠ y →
    H z = H w → I z = I w

structure Traces {α : Type} (X : Finset α) (I H : α → Fin 4)
    (a b u v r s : Fin 4) : Prop where
  ne : r ≠ s
  left : ∀ z ∈ X, I z = a → H z ≠ u → H z ≠ r ∧ H z ≠ s
  right : ∀ z ∈ X, I z = b → H z ≠ v → H z ≠ r ∧ H z ≠ s
  diff : ∀ z ∈ X, ∀ w ∈ X, I z = a → I w = b → H z ≠ u → H w ≠ v → H z ≠ H w

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4}
  {a b u v r s : Fin 4} {x y : α} {C : Finset β} {M : β → α → Fin 4} {i : β}

theorem NoSpan.swap (h : NoSpan X I H x y) : NoSpan X I H y x :=
  fun _ hz _ hw zy zx wy wx => h _ hz _ hw zx zy wx wy

theorem Traces.swap (h : Traces X I H a b u v r s) : Traces X I H a b u v s r :=
  ⟨h.ne.symm,
   fun z hz za zu => (h.left z hz za zu).symm,
   fun w hw wb wv => (h.right w hw wb wv).symm,h.diff⟩

theorem Traces.full (h : Traces X I H a b u v r s)
    {z w : α} (hz : z ∈ X) (hw : w ∈ X) (za : I z = a) (wb : I w = b)
    (zu : H z ≠ u) (wv : H w ≠ v) :
    FourColours r s (H z) (H w) ∧
    (∀ p ∈ X, I p = a → H p = u ∨ H p = H z) ∧
    (∀ p ∈ X, I p = b → H p = v ∨ H p = H w) := by
  obtain ⟨zr,zs⟩ := h.left z hz za zu
  obtain ⟨wr,ws⟩ := h.right w hw wb wv
  have four : FourColours r s (H z) (H w) :=
    ⟨h.ne,zr.symm,wr.symm,zs.symm,ws.symm,h.diff _ hz _ hw za wb zu wv⟩
  refine ⟨four,?_,?_⟩
  · intro p hp pa
    by_cases pu : H p = u
    · exact .inl pu
    obtain ⟨pr,ps⟩ := h.left p hp pa pu
    exact .inr ((((four.all (H p)).resolve_left pr).resolve_left ps).resolve_right
      (h.diff _ hp _ hw pa wb pu wv))
  · intro p hp pb
    by_cases pv : H p = v
    · exact .inl pv
    obtain ⟨pr,ps⟩ := h.right p hp pb pv
    exact .inr ((((four.all (H p)).resolve_left pr).resolve_left ps).resolve_left
      (h.diff _ hz _ hp za pb zu pv).symm)

theorem Pivot.direct_traces (p : Pivot X C M i x y a b)
    (d : Directed X (M i) H x y a b) (no : NoSpan X (M i) H x y) :
    Traces X (M i) H a b (H x) (H y) (H x) (H y) := by
  refine ⟨d.ne,?_,?_,?_⟩
  · intro z hz za zx
    obtain ⟨nx,ny⟩ := p.away_a za
    exact ⟨zx,fun e => p.ab (za.symm.trans (d.onlyY z hz nx ny e))⟩
  · intro z hz zb zy
    obtain ⟨nx,ny⟩ := p.away_b zb
    exact ⟨fun e => p.ab ((d.onlyX z hz nx ny e).symm.trans zb),zy⟩
  · intro z hz w hw za wb _ _ e
    obtain ⟨zx,zy⟩ := p.away_a za
    obtain ⟨wx,wy⟩ := p.away_b wb
    exact p.ab (za.symm.trans ((no z hz w hw zx zy wx wy e).trans wb))

theorem Pivot.span_traces (p : Pivot X C M i x y a b)
    (d : Along X (M i) G x y a b u) (no : Confined X (M i) G x y u) :
    Traces X (M i) G a b u u (G x) u := by
  refine ⟨d.ne.symm,?_,?_,?_⟩
  · intro z hz za zu
    obtain ⟨nx,ny⟩ := p.away_a za
    exact ⟨d.only z hz nx ny,zu⟩
  · intro z hz zb zu
    obtain ⟨nx,ny⟩ := p.away_b zb
    exact ⟨d.only z hz nx ny,zu⟩
  · intro z hz w hw za wb zu _ e
    obtain ⟨zx,zy⟩ := p.away_a za
    obtain ⟨wx,wy⟩ := p.away_b wb
    exact p.ab (za.symm.trans ((no z hz w hw zx zy wx wy e zu).trans wb))

/-- The excluded three-edge walk rules out an additional type of taxon. -/
theorem Distant.two (far : Distant X H G x y u)
    {p q : α} (hp : p ∈ X) (hq : q ∈ X) (ph : H p = H x) (qg : G q = u)
    (ng : G p ≠ G x) (nh : H q ≠ H y) (ne : H x ≠ H y) (un : u ≠ G x)
    (hs : ∀ z ∈ X, I z = a → H z = H x ∨ H z = H q)
    (gs : ∀ z ∈ X, I z = a → G z = u ∨ G z = G p) :
    ∀ z ∈ X, I z = a → H z = H p ∧ G z = G p ∨ H z = H q ∧ G z = G q := by
  intro z hz za
  rcases hs z hz za with zh | zh <;> rcases gs z hz za with zg | zg
  · exact (far.miss ne un hz zh zg).elim
  · exact .inl ⟨zh.trans ph.symm,zg⟩
  · exact .inr ⟨zh,zg.trans qg.symm⟩
  · exact (far _ hp _ hq _ hz ph qg ng nh zg zh).elim

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## MixedChart -/

/-!
Configurations I and II share the same two distance arguments,
one for each side of the separating split.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4}
  {a b u v : Fin 4} {x y : α} {C : Finset β} {M : β → α → Fin 4} {i j g : β}

theorem mixed_chart (p : Pivot X C M i x y a b)
    (d : Directed X (M i) H x y a b) (no : NoSpan X (M i) H x y)
    (other : Traces X (M i) G a b u v (G x) u)
    (ra : Reaches X (M i) G u a) (rb : Reaches X (M i) G v b)
    (types : (G y = u ∧ v = G x) ∨ (G y = G x ∧ v = u))
    (l : Distant X H G x y u) (r : Distant X H G y x v) :
    HasChart X (M i) H G := by
  obtain ⟨A,hA,hax,aa⟩ := d.rx
  obtain ⟨B,hB,hby,bb⟩ := d.ry
  obtain ⟨P,hP,gpu,pa⟩ := ra
  obtain ⟨Q,hQ,gqv,qb⟩ := rb
  have un := other.ne.symm
  have vn : v ≠ G y := by
    rcases types with ⟨ey,ev⟩ | ⟨ey,ev⟩
    · rw [ey,ev]
      exact other.ne
    · rw [ey,ev]
      exact un
  have hpx : H P ≠ H x := fun e => l.miss d.ne un hP e gpu
  have hqy : H Q ≠ H y := fun e => r.miss d.ne.symm vn hQ e gqv
  have gau : G A ≠ u := fun e => l.miss d.ne un hA hax e
  have gbv : G B ≠ v := fun e => r.miss d.ne.symm vn hB hby e
  obtain ⟨hc,hl,hr⟩ := (p.direct_traces d no).full hP hQ pa qb hpx hqy
  obtain ⟨gc,gl,gr⟩ := other.full hA hB aa bb gau gbv
  have gby : G B ≠ G y := by
    rcases types with ⟨ey,_⟩ | ⟨ey,_⟩
    · exact fun e => gc.bd (ey.symm.trans e.symm)
    · exact fun e => gc.ad (ey.symm.trans e.symm)
  have L := l.two hA hP hax gpu gc.ac.symm hc.bc.symm d.ne un hl gl
  have R := r.two hB hQ hby gqv gby hc.ad.symm d.ne.symm vn hr gr
  have cov := p.fill aa bb pa qb L R
  let row : Fin 6 → α := ![A,B,P,Q,x,y]
  have Hr (n : Fin 3) (hn : n ≠ 2) : Reads H row (hpat n) := by
    refine ⟨_,hc.inj,?_⟩
    simp only [hpat,if_neg hn]
    intro t
    fin_cases t
    · exact hax
    · exact hby
    · rfl
    · rfl
    · rfl
    · rfl
  rcases types with ⟨ey,ev⟩ | ⟨ey,ev⟩
  · refine ⟨0,row,p.line hA hB hP hQ,cov,p.iread aa bb pa qb,Hr _ (by decide),_,gc.inj,?_⟩
    intro t
    fin_cases t
    · rfl
    · rfl
    · exact gpu
    · exact gqv.trans ev
    · rfl
    · exact ey
  · refine ⟨1,row,p.line hA hB hP hQ,cov,p.iread aa bb pa qb,Hr _ (by decide),_,gc.inj,?_⟩
    intro t
    fin_cases t
    · rfl
    · rfl
    · exact gpu
    · exact gqv.trans ev
    · rfl
    · exact ey

variable [DecidableEq α] [DecidableEq β]

theorem Corner.mixed_chart (p : Corner X C M i x y a b)
    (d : Directed X (M i) (M j) x y a b) (no : NoSpan X (M i) (M j) x y)
    (other : Traces X (M i) (M g) a b u v (M g x) u)
    (ra : Reaches X (M i) (M g) u a) (rb : Reaches X (M i) (M g) v b)
    (types : (M g y = u ∧ v = M g x) ∨ (M g y = M g x ∧ v = u))
    (left : Exposes X {i,j,g} M (p.cut true true))
    (right : Exposes X {i,j,g} M (p.cut false false)) :
    HasChart X (M i) (M j) (M g) := by
  refine Bio.perfect_phylogeny_local_obstructions_four_states.mixed_chart
    p.base d no other ra rb types ?_ ?_
  · obtain ⟨D,hs,nc,disp⟩ := left
    obtain ⟨B,hB,by',bb⟩ := d.ry
    obtain ⟨P,hP,gpu,pa⟩ := ra
    obtain ⟨Q,hQ,gqv,qb⟩ := rb
    refine distant_of_mixed hs nc (disp j (by simp)) (disp g (by simp)) p.base.hx p.base.hy
      hB hQ (by simp) ?_ ?_ ⟨P,hP,gpu,?_⟩ d.ne by' other.ne ?_
    · simp [(p.cut_sep true true B hB).2 bb]
    · simp [(p.cut_sep true true Q hQ).2 qb]
    · simp [(p.cut_sep true true P hP).1 pa]
    · rcases types with ⟨ey,ev⟩ | ⟨ey,ev⟩
      · exact .inl ⟨ey,gqv.trans ev⟩
      · exact .inr ⟨ey,gqv.trans ev⟩
  · obtain ⟨D,hs,nc,disp⟩ := right
    obtain ⟨A,hA,ax,aa⟩ := d.rx
    obtain ⟨P,hP,gpu,pa⟩ := ra
    obtain ⟨Q,hQ,gqv,qb⟩ := rb
    refine distant_of_mixed hs nc (disp j (by simp)) (disp g (by simp)) p.base.hy p.base.hx
      hA hP (by simp) ?_ ?_ ⟨Q,hQ,gqv,?_⟩ d.ne.symm ax ?_ ?_
    · simp [(p.cut_sep false false A hA).1 aa]
    · simp [(p.cut_sep false false P hP).1 pa]
    · simp [(p.cut_sep false false Q hQ).2 qb]
    · rcases types with ⟨ey,ev⟩ | ⟨ey,ev⟩
      · rw [ey,ev]
        exact other.ne.symm
      · rw [ey,ev]
        exact other.ne
    · rcases types with ⟨ey,ev⟩ | ⟨ey,ev⟩
      · exact .inl ⟨ev.symm,gpu.trans ey.symm⟩
      · exact .inr ⟨ey.symm,gpu.trans ev.symm⟩

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## ParallelChart -/

/-!
Configuration III. Separating cuts distinguish the two traces on
each side. Four labels then force the two traces to exhaust the side.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4}
  {a b : Fin 4} {x y A P B Q : α} {C : Finset β} {M : β → α → Fin 4} {i j g : β}

def Distinguishes (X : Finset α) (I H G : α → Fin 4) (x y : α) (a : Fin 4) : Prop :=
  ∀ p ∈ X, ∀ q ∈ X, I p = a → I q = a → H p = H x → H q = H y → G p ≠ G q

namespace Pivot
variable (p : Pivot X C M i x y a b)

include p

theorem parallel_miss (d : Directed X (M i) H x y a a)
    (hB : B ∈ X) (bb : M i B = b) : H B ≠ H x ∧ H B ≠ H y := by
  obtain ⟨bx,by'⟩ := p.away_b bb
  exact ⟨fun e => p.ab ((d.onlyX _ hB bx by' e).symm.trans bb),
         fun e => p.ab ((d.onlyY _ hB bx by' e).symm.trans bb)⟩

theorem parallel_four (d : Directed X (M i) H x y a a)
    (hB : B ∈ X) (hQ : Q ∈ X) (bb : M i B = b) (qb : M i Q = b)
    (ne : H B ≠ H Q) : FourColours (H x) (H y) (H B) (H Q) := by
  obtain ⟨bx,by'⟩ := p.parallel_miss d hB bb
  obtain ⟨qx,qy⟩ := p.parallel_miss d hQ qb
  exact ⟨d.ne,bx.symm,qx.symm,by'.symm,qy.symm,ne⟩

theorem parallel_side (e : Directed X (M i) G x y b b)
    (no : NoSpan X (M i) H x y) (diff : Distinguishes X (M i) H G x y a)
    (hA : A ∈ X) (hP : P ∈ X) (hB : B ∈ X) (hQ : Q ∈ X)
    (aa : M i A = a) (pa : M i P = a) (bb : M i B = b) (qb : M i Q = b)
    (ax : H A = H x) (py : H P = H y)
    (hc : FourColours (H x) (H y) (H B) (H Q))
    (gc : FourColours (G x) (G y) (G A) (G P)) :
    ∀ z ∈ X, M i z = a → H z = H A ∧ G z = G A ∨ H z = H P ∧ G z = G P := by
  intro z hz za
  have different (w) (hw : w ∈ X) (wb : M i w = b) : H z ≠ H w := by
    obtain ⟨zx,zy⟩ := p.away_a za
    obtain ⟨wx,wy⟩ := p.away_b wb
    exact fun eq => p.ab (za.symm.trans ((no z hz w hw zx zy wx wy eq).trans wb))
  obtain ⟨gx,gy⟩ := p.flip.parallel_miss e hz za
  have ge := ((gc.all (G z)).resolve_left gx).resolve_left gy
  rcases hc.all (H z) with hx | hy | hb | hq
  · exact .inl ⟨hx.trans ax.symm,ge.resolve_right (diff _ hz _ hP za pa hx py)⟩
  · exact .inr ⟨hy.trans py.symm,ge.resolve_left (diff _ hA _ hz aa za ax hy).symm⟩
  · exact (different _ hB bb hb).elim
  · exact (different _ hQ qb hq).elim

theorem parallel_chart (d : Directed X (M i) H x y a a) (e : Directed X (M i) G x y b b)
    (no : NoSpan X (M i) H x y) (no' : NoSpan X (M i) G x y)
    (diff : Distinguishes X (M i) H G x y a) (diff' : Distinguishes X (M i) G H x y b) :
    HasChart X (M i) H G := by
  obtain ⟨A,hA,ax,aa⟩ := d.rx
  obtain ⟨P,hP,py,pa⟩ := d.ry
  obtain ⟨B,hB,bx,bb⟩ := e.rx
  obtain ⟨Q,hQ,qy,qb⟩ := e.ry
  have hc := p.parallel_four d hB hQ bb qb (diff' _ hB _ hQ bb qb bx qy)
  have gc := p.flip.parallel_four e hA hP aa pa (diff _ hA _ hP aa pa ax py)
  have L := p.parallel_side e no diff hA hP hB hQ aa pa bb qb ax py hc gc
  have R := p.flip.parallel_side d no' diff' hB hQ hA hP bb qb aa pa bx qy gc hc
  refine ⟨2,![A,B,P,Q,x,y],p.line hA hB hP hQ,p.fill aa bb pa qb L ?_,
    p.iread aa bb pa qb,⟨_,hc.inj,?_⟩,⟨_,gc.inj,?_⟩⟩
  · intro z hz zb
    exact (R z hz zb).imp And.symm And.symm
  · intro t
    fin_cases t
    · exact ax
    · rfl
    · exact py
    · rfl
    · rfl
    · rfl
  · intro t
    fin_cases t
    · rfl
    · exact bx
    · rfl
    · exact qy
    · rfl
    · rfl

end Pivot

variable [DecidableEq α] [DecidableEq β]

theorem Corner.parallel_chart (p : Corner X C M i x y a b)
    (d : Directed X (M i) (M j) x y a a) (e : Directed X (M i) (M g) x y b b)
    (no : NoSpan X (M i) (M j) x y) (no' : NoSpan X (M i) (M g) x y)
    (left : Exposes X {i,j,g} M (p.cut true false))
    (right : Exposes X {i,j,g} M (p.cut false true)) :
    HasChart X (M i) (M j) (M g) := by
  refine p.base.parallel_chart d e no no' ?_ ?_
  · intro A hA P hP aa _ ax py
    obtain ⟨B,hB,bx,bb⟩ := e.rx
    obtain ⟨D,hs,nc,disp⟩ := left
    refine apart_of_parallel hs nc (disp j (by simp)) (disp g (by simp)) p.base.hx
      p.base.hy hA hP hB ?_ (by simp) ?_ d.ne ax py
      (p.base.flip.parallel_miss e hA aa).1.symm bx
    · simp [(p.cut_sep true false A hA).1 aa]
    · simp [(p.cut_sep true false B hB).2 bb]
  · intro B hB Q hQ bb _ bx qy
    obtain ⟨A,hA,ax,aa⟩ := d.rx
    obtain ⟨D,hs,nc,disp⟩ := right
    refine apart_of_parallel hs nc (disp g (by simp)) (disp j (by simp)) p.base.hx
      p.base.hy hB hQ hA ?_ (by simp) ?_ e.ne bx qy
      (p.base.parallel_miss d hB bb).1.symm ax
    · simp [(p.cut_sep false true B hB).2 bb]
    · simp [(p.cut_sep false true A hA).1 aa]

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Core -/

/-!
Select a three-column core. With seven columns there are two cores
sharing their first two columns and having different third columns.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type}

structure Core (X : Finset α) (C : Finset β) (M : β → α → Fin 4) (i j g : β) : Prop where
  hi : i ∈ C
  hj : j ∈ C
  hg : g ∈ C
  ji : j ≠ i
  gi : g ≠ i
  jg : j ≠ g
  chart : HasChart X (M i) (M j) (M g)

variable [DecidableEq α] [DecidableEq β] {X : Finset α}
  {C : Finset β} {M : β → α → Fin 4}
  {i j g : β} {a b : Fin 4} {x y : α} {f : Bool}

theorem Corner.core (p : Corner X C M i x y a b)
    (s : Square (C.erase i) p.hits p.blocks)
    (hb : j ∈ p.blocks false f) (ne : M j x ≠ M j y)
    (hb' : g ∈ p.blocks true (!f)) (keep : Survives p.hits j g) :
    Core X C M i j g := by
  obtain ⟨ji,hj⟩ := mem_erase.mp (p.mem_blocks.mp hb).1
  obtain ⟨gi,hg⟩ := mem_erase.mp (p.mem_blocks.mp hb').1
  have jg : j ≠ g := fun eq => p.distinct s hb ne (eq.symm ▸ hb')
  refine ⟨p.hi,hj,hg,ji,gi,jg,?_⟩
  have hfree := s.alternatives ⟨j,hb⟩
  have right := p.triple s hj hg keep hfree.1
  have left := p.triple s hj hg keep hfree.2.1
  obtain ⟨d,no⟩ := p.plain s hb ne
  cases f
  · have ne' : M g x ≠ M g y := fun eq => (p.span s hb' eq).1 rfl
    obtain ⟨e,no'⟩ := p.plain s hb' ne'
    exact p.parallel_chart d e no no' left right
  · by_cases eq : M g x = M g y
    · obtain ⟨_,u,e,no'⟩ := p.span s hb' eq
      exact p.mixed_chart d no (p.base.span_traces e no') e.ra e.rb
        (.inr ⟨eq.symm,rfl⟩) left right
    · obtain ⟨e,no'⟩ := p.plain s hb' eq
      have tr := (p.base.swap.direct_traces (H := M g) e.flip
        (NoSpan.swap (H := M g) (I := M i) no')).swap
      exact p.mixed_chart d no tr e.ry e.rx (.inl ⟨rfl,rfl⟩) left right

omit [DecidableEq α] [DecidableEq β] in
theorem First.cores (h : First X C M) (hc : C.card < X.card) (full : Full X C) :
    ∃ i j g, Core X C M i j g ∧ (7 ≤ C.card → ∃ k, g ≠ k ∧ Core X C M i j k) := by
  classical
  obtain ⟨i,x,y,a,b,p,j,f,hb,ne⟩ := h.guarded_corner hc
  have s := p.counts h full
  obtain ⟨g,bg,keep⟩ := s.pair hb
  refine ⟨i,j,g,p.core s hb ne bg keep,?_⟩
  intro seven
  have six : 6 ≤ (C.erase i).card := by
    have := card_erase_add_one p.hi
    omega
  have two := s.two_blockers six ⟨g,bg⟩
  obtain ⟨k,hk,l,hl,kl⟩ := one_lt_card.mp two
  by_cases eq : g = k
  · exact ⟨l,fun e => kl (eq.symm.trans e),p.core s hb ne hl (s.six_keep six _ _)⟩
  · exact ⟨k,eq,p.core s hb ne hk (s.six_keep six _ _)⟩

#print axioms First.cores

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Chains -/

/-!
For each omitted row of the chart, order the other five so that
successive rows are linked in a state avoiding the omitted row.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

namespace Chart

def route : Fin 3 → Fin 6 → Fin 5 → Fin 6 :=
  ![![![2,5,1,3,4], ![3,4,0,2,5], ![0,4,3,1,5],
      ![1,5,2,0,4], ![0,2,5,1,3], ![1,3,4,0,2]],
    ![![2,3,1,5,4], ![3,2,0,4,5], ![0,4,5,1,3],
      ![1,5,4,0,2], ![0,2,3,1,5], ![1,3,2,0,4]],
    ![![2,5,3,1,4], ![3,5,2,0,4], ![0,4,1,3,5],
      ![1,4,0,2,5], ![0,2,5,3,1], ![2,0,4,1,3]]]

abbrev Adj (n : Fin 3) (t u v : Fin 6) : Prop :=
  (ipat u = ipat v ∧ ipat u ≠ ipat t) ∨
  (hpat n u = hpat n v ∧ hpat n u ≠ hpat n t) ∨
  (gpat n u = gpat n v ∧ gpat n u ≠ gpat n t)

theorem index : ∀ (n : Fin 3) (u v : Fin 6),
    ipat u = ipat v → hpat n u = hpat n v → u = v := by decide

set_option maxRecDepth 8192 in
theorem routes : ∀ (n : Fin 3) (t : Fin 6),
    let r := route n t
    Adj n t (r 0) (r 1) ∧ Adj n t (r 1) (r 2) ∧
    Adj n t (r 2) (r 3) ∧ Adj n t (r 3) (r 4) ∧
    ∀ z, z ≠ t → z = r 0 ∨ z = r 1 ∨ z = r 2 ∨ z = r 3 ∨ z = r 4 := by decide

theorem connected (n : Fin 3) (t : Fin 6) (s : Fin 6 → Bool)
    (link : ∀ u v, Adj n t u v → s u = s v) :
    ∀ u v, u ≠ t → v ≠ t → s u = s v := by
  obtain ⟨e,f,g,h,all⟩ := routes n t
  have ea := link _ _ e
  have eb := ea.trans (link _ _ f)
  have ec := eb.trans (link _ _ g)
  have ed := ec.trans (link _ _ h)
  have one (u) (hu : u ≠ t) : s (route n t 0) = s u := by
    rcases all u hu with rfl | rfl | rfl | rfl | rfl
    · rfl
    · exact ea
    · exact eb
    · exact ec
    · exact ed
  exact fun u v hu hv => (one u hu).symm.trans (one v hv)

end Chart

def cell {α : Type} (I H : α → Fin 4) (x z : α) : Bool :=
  decide (I z = I x ∧ H z = H x)

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4}
  {n : Fin 3} {r : Fin 6 → α} {x y z : α} {s : α → Bool}

theorem mem_cell : cell I H x z = true ↔ I z = I x ∧ H z = H x := by simp [cell]

@[simp] theorem cell_center (I H : α → Fin 4) (x : α) : cell I H x x = true := by simp [cell]

theorem cell_eq (e : cell I H x z = true) : cell I H z = cell I H x := by
  obtain ⟨ei,eh⟩ := mem_cell.mp e
  funext u
  simp [cell,ei,eh]

theorem cell_sep (e : cell I H x z = false) (f : cell I H x y = true) :
    cell I H y z = false := by rw [cell_eq f,e]

namespace Chart

variable (q : Chart X I H G n r)

include q

theorem same (hx : x ∈ X) (hz : z ∈ X) (e : cell I H x z = true) : G z = G x := by
  obtain ⟨u,ix,hx',gx⟩ := q.all _ hx
  obtain ⟨v,iz,hz',gz⟩ := q.all _ hz
  obtain ⟨ei,eh⟩ := mem_cell.mp e
  have eq := index n v u ((q.iread.rel _ _).mp (iz.symm.trans (ei.trans ix)))
    ((q.hread.rel _ _).mp (hz'.symm.trans (eh.trans hx')))
  exact gz.trans ((congrArg (G ∘ r) eq).trans gx.symm)

theorem outside (ci : Clear X I s) (ch : Clear X H s) (cg : Clear X G s)
    (hx : x ∈ X) (hy : y ∈ X) (hz : z ∈ X)
    (ey : cell I H x y = true) (ez : cell I H x z = true) (diff : s y ≠ s z) :
    ∀ u ∈ X, ∀ v ∈ X, cell I H x u = false → cell I H x v = false → s u = s v := by
  obtain ⟨t,ix,hx',gx⟩ := q.all _ hx
  obtain ⟨iy,hy'⟩ := mem_cell.mp ey
  obtain ⟨iz,hz'⟩ := mem_cell.mp ez
  have di : Bridge.Divides X s I (I (r t)) := ⟨y,hy,z,hz,iy.trans ix,iz.trans ix,diff⟩
  have dh : Bridge.Divides X s H (H (r t)) := ⟨y,hy,z,hz,hy'.trans hx',hz'.trans hx',diff⟩
  have dg : Bridge.Divides X s G (G (r t)) :=
    ⟨y,hy,z,hz,(q.same hx hy ey).trans gx,(q.same hx hz ez).trans gx,diff⟩
  have link (u v) (a : Adj n t u v) : (s ∘ r) u = (s ∘ r) v := by
    rcases a with ⟨e,ne⟩ | ⟨e,ne⟩ | ⟨e,ne⟩
    · exact ci.constant di (q.live u) (q.live v) ((q.iread.rel _ _).mpr e)
        (fun h => ne ((q.iread.rel _ _).mp h))
    · exact ch.constant dh (q.live u) (q.live v) ((q.hread.rel _ _).mpr e)
        (fun h => ne ((q.hread.rel _ _).mp h))
    · exact cg.constant dg (q.live u) (q.live v) ((q.gread.rel _ _).mpr e)
        (fun h => ne ((q.gread.rel _ _).mp h))
  have toRow (u : α) (hu : u ∈ X) (off : cell I H x u = false) :
      ∃ l, l ≠ t ∧ s u = s (r l) := by
    obtain ⟨l,iu,hu',_⟩ := q.all _ hu
    have ne : ¬ (I u = I (r t) ∧ H u = H (r t)) := by
      rintro ⟨a,b⟩
      have : cell I H x u = true := mem_cell.mpr ⟨a.trans ix.symm,b.trans hx'.symm⟩
      exact Bool.noConfusion (off.symm.trans this)
    refine ⟨l,fun e => ne (by rw [← e]; exact ⟨iu,hu'⟩),?_⟩
    by_cases e : I u = I (r t)
    · exact ch.constant dh hu (q.live _) hu' (fun f => ne ⟨e,f⟩)
    exact ci.constant di hu (q.live _) iu e
  intro u hu v hv eu ev
  obtain ⟨l,lt,ul⟩ := toRow _ hu eu
  obtain ⟨m,mt,vm⟩ := toRow _ hv ev
  exact ul.trans ((connected n t (s ∘ r) link l m lt mt).trans vm.symm)

end Chart
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## SplitSix -/

/-!
Each cell is determined by the first two columns of the chart.
Every display containing the three columns can expose every cell.
With seven columns two different third columns suffice for the
split count to contradict minimal failure.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4} {x y : α}
  {n : Fin 3} {r : Fin 6 → α} {C D : Finset β} {M : β → α → Fin 4} {i j g : β}

namespace Chart
variable (q : Chart X I H G n r)

include q

theorem row_eq {u v} (ei : I (r u) = I (r v)) (eh : H (r u) = H (r v)) : u = v :=
  index n u v ((q.iread.rel _ _).mp ei) ((q.hread.rel _ _).mp eh)

theorem inj : Function.Injective r := fun _ _ e => q.row_eq (congrArg I e) (congrArg H e)

theorem other_rows (hx : x ∈ X) : 5 ≤ (shore X (cell I H x) false).card := by
  obtain ⟨t,ix,hx',_⟩ := q.all _ hx
  have sub : (univ.erase t).card ≤ (shore X (cell I H x) false).card := by
    refine card_le_card_of_injOn r ?_ q.inj.injOn
    intro l hl
    refine mem_filter.mpr ⟨q.live l,?_⟩
    cases e : cell I H x (r l)
    · rfl
    obtain ⟨ei,eh⟩ := mem_cell.mp e
    exact ((mem_erase.mp hl).1 (q.row_eq (ei.trans ix) (eh.trans hx'))).elim
  have := card_erase_add_one (mem_univ t)
  rw [card_univ,Fintype.card_fin] at this
  omega

theorem duplicate (hn : 7 ≤ X.card) :
    ∃ x ∈ X, 2 ≤ (shore X (cell I H x) true).card := by
  classical
  have less : (univ.image r).card < X.card := by
    have le : (univ.image r).card ≤ 6 := by simpa using (card_image_le (s := univ) (f := r))
    omega
  obtain ⟨x,hx,off⟩ := exists_mem_notMem_of_card_lt_card less
  obtain ⟨t,ix,hx',_⟩ := q.all _ hx
  refine ⟨x,hx,one_lt_card.mpr ⟨x,mem_filter.mpr ⟨hx,cell_center _ _ _⟩,
    r t,mem_filter.mpr ⟨q.live _,mem_cell.mpr ⟨ix.symm,hx'.symm⟩⟩,?_⟩⟩
  exact fun e => off (mem_image.mpr ⟨t,mem_univ t,e.symm⟩)

end Chart

theorem HasChart.force (h : HasChart X (M i) (M j) (M g)) (hx : x ∈ X)
    (hi : i ∈ D) (hj : j ∈ D) (hg : g ∈ D) (good : Compatible X D M) :
    Exposes X D M (cell (M i) (M j) x) := by
  obtain ⟨n,r,q⟩ := h
  obtain ⟨F,nc,disp⟩ := good
  let c : α → Fin 4 := fun z => if cell (M i) (M j) x z then 0 else 1
  refine Two.expose_congr (t := stateCut c 0) (expose_state nc disp ?_) ?_
  · intro s hs y hy z hz cy cz diff u hu v hv cu cv
    have e : Exposes X D M s := ⟨F,hs,nc,disp⟩
    simp [c] at cy cz cu cv
    exact q.outside (e.clear hi) (e.clear hj) (e.clear hg) hx hy hz cy cz diff _ hu _ hv cu cv
  · intro u _
    cases e : cell (M i) (M j) x u <;> simp [stateCut,c,e]

theorem First.six (h : First X C M) (he : EightTest) (hn : 9 ≤ X.card) :
    C.card = 6 ∧ ∃ i j g, Core X C M i j g := by
  classical
  have high := h.high he hn
  obtain ⟨i,j,g,core,more⟩ := h.cores (by omega) (eight_full he X C)
  refine ⟨?_,i,j,g,core⟩
  have low := h.size
  by_contra ne
  obtain ⟨k,gk,core'⟩ := more (by omega)
  obtain ⟨n,r,q⟩ := core.chart
  obtain ⟨x,hx,big⟩ := q.duplicate (by omega)
  let J := (C.erase i).erase j
  have freq : Frequent X C M (cell (M i) (M j) x) J := by
    refine ⟨(erase_subset _ _).trans (erase_subset _ _),?_⟩
    intro l hl
    obtain ⟨lj,hl⟩ := mem_erase.mp hl
    obtain ⟨li,hl⟩ := mem_erase.mp hl
    have hi := mem_erase.mpr ⟨li.symm,core.hi⟩
    have hj := mem_erase.mpr ⟨lj.symm,core.hj⟩
    by_cases gl : g = l
    · exact core'.chart.force hx hi hj
        (mem_erase.mpr ⟨fun e => gk (gl.trans e.symm),core'.hg⟩) (h.erase hl)
    exact core.chart.force hx hi hj (mem_erase.mpr ⟨gl,core.hg⟩) (h.erase hl)
  have both (b : Bool) : 2 ≤ (shore X (cell (M i) (M j) x) b).card := by
    cases b
    · exact le_trans (by decide) (q.other_rows hx)
    exact big
  have bound := split_bound_of_full_arity h freq both (fun Y => eight_full he Y C)
  have := card_erase_add_one core.hi
  have := card_erase_add_one (mem_erase.mpr ⟨core.ji,core.hj⟩)
  unfold J at bound
  omega

#print axioms First.six

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## TripleCount -/

/-!
A marked three-column obstruction with at most one uncovered taxon
must have at least two columns of full arity.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {Y : Finset α} {J : Finset β} {N : β → α → Fin 4}
  {l m : β} {z : α}

theorem four_nongaps {v : α → Fin 4} {a b : Fin 4} (ab : a ≠ b)
    (na : ¬ SparseState Y v a) (nb : ¬ SparseState Y v b) :
    (Singles Y v).card + 4 ≤ Y.card := by
  classical
  obtain ⟨p,hp,q,hq,pa,qa,pq⟩ := nonsparse_pair na
  obtain ⟨r,hr,t,ht,rb,tb,rt⟩ := nonsparse_pair nb
  have pr : p ≠ r := fun e => ab (pa.symm.trans ((congrArg v e).trans rb))
  have pt : p ≠ t := fun e => ab (pa.symm.trans ((congrArg v e).trans tb))
  have qr : q ≠ r := fun e => ab (qa.symm.trans ((congrArg v e).trans rb))
  have qt : q ≠ t := fun e => ab (qa.symm.trans ((congrArg v e).trans tb))
  let S := Singles Y v
  have ps : p ∉ S := fun h => na (pa ▸ (mem_singles.mp h).2)
  have qs : q ∉ S := fun h => na (qa ▸ (mem_singles.mp h).2)
  have rs : r ∉ S := fun h => nb (rb ▸ (mem_singles.mp h).2)
  have ts : t ∉ S := fun h => nb (tb ▸ (mem_singles.mp h).2)
  have sub : S ⊆ Y := fun _ h => (mem_singles.mp h).1
  have le := card_le_card (insert_subset hp (insert_subset hq (insert_subset hr (insert_subset ht sub))))
  rw [card_insert_of_notMem (by simp [pq,pr,pt,ps]),
    card_insert_of_notMem (by simp [qr,qt,qs]),
    card_insert_of_notMem (by simp [rt,rs]),card_insert_of_notMem ts] at le
  exact le

theorem gaps_arity [DecidableEq β] (hl : l ∈ J) (bad : ¬ Compatible Y J N)
    (ok : Compatible Y (J.erase l) N) :
    (Singles Y (N l)).card + 2 ≤ (Y.image (N l)).card := by
  obtain ⟨S,le,sub⟩ := singleton_slots_image hl bad ok
  have incl : Singles Y (N l) ⊆ S := by
    intro x hx
    obtain ⟨hx,sx⟩ := mem_singles.mp hx
    exact sub x hx (fun y hy e => sx y hy x hx e rfl)
  exact (Nat.add_le_add_right (card_le_card incl) 2).trans le

theorem triple_count [DecidableEq β]
    (hj : J.card = 3) (hz : z ∈ Y)
    (bad : ¬ Compatible Y J N)
    (ok : ∀ i ∈ J, Compatible Y (J.erase i) N)
    (cover : ∀ x ∈ Y, x ≠ z → ∃ j ∈ J, x ∈ Singles Y (N j))
    (hl : l ∈ J) (hm : m ∈ J) (ne : l ≠ m)
    (small : (Y.image (N l)).card ≠ 4) (small' : (Y.image (N m)).card ≠ 4) : False := by
  classical
  let f := fun j => (Singles Y (N j)).card
  have low : Y.card ≤ (∑ j ∈ J, f j) + 1 := by
    have sub : Y.erase z ⊆ J.biUnion (fun j => Singles Y (N j)) := by
      intro x hx
      obtain ⟨xz,hx⟩ := mem_erase.mp hx
      exact mem_biUnion.mpr (cover _ hx xz)
    have le : (Y.erase z).card ≤ ∑ j ∈ J, f j := (card_le_card sub).trans card_biUnion_le
    have := card_erase_add_one hz
    omega
  have limit (j) (h : j ∈ J) : f j + 4 ≤ Y.card := by
    obtain ⟨a,b,ab,na,nb⟩ := essential_states bad (ok _ h)
    exact four_nongaps ab na nb
  have big : 6 ≤ Y.card := by
    have sum := sum_le_sum limit
    rw [sum_add_distrib] at sum
    have t : (∑ _j ∈ J, 4) = 12 := by simp [hj]
    have w : (∑ _j ∈ J, Y.card) = 3 * Y.card := by simp [hj]
    omega
  have ar (j) (h : j ∈ J) : f j + 2 ≤ (Y.image (N j)).card :=
    gaps_arity h bad (ok _ h)
  have bound (j) : (Y.image (N j)).card ≤ 4 := by simpa using (Y.image (N j)).card_le_univ
  have h₁ := ar l hl
  have h₂ := ar m hm
  have h₃ := bound l
  have h₄ := bound m
  have hm' := mem_erase.mpr ⟨ne.symm,hm⟩
  let L := (J.erase l).erase m
  have sub : L ⊆ J := (erase_subset _ _).trans (erase_subset _ _)
  have single : L.card = 1 := by
    have := card_erase_add_one hl
    have := card_erase_add_one hm'
    unfold L
    omega
  have last : ∑ j ∈ L, f j ≤ 2 := by
    calc
      _ ≤ ∑ _j ∈ L, 2 := sum_le_sum fun j h => by
        have := ar j (sub h)
        have := bound j
        omega
      _ = 2 := by simp [single]
  rw [← sum_erase_add _ _ hl,← sum_erase_add _ _ hm'] at low
  unfold L at last
  omega

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## MarkedCases -/

/-!
A marker may represent different outside taxa in different columns.
Full arity in a marked column makes every outside taxon an equally
good representative of the marker.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} [DecidableEq α] {X : Finset α} {J C : Finset β} {M : β → α → Fin 4}
  {l m : β} {x y z : α} {s : α → Bool} {r : β → α}

theorem MarkOK.outside_value (hr : MarkOK X C M s true r) (hl : l ∈ C)
    (hz : z ∈ shore X s false)
    (full : ((insert z (shore X s true)).image (marked M s true r l)).card = 4)
    (hy : y ∈ shore X s false) : M l y = marked M s true r l z := by
  let Y := insert z (shore X s true)
  let N := marked M s true r
  have hh : Y.image (N l) = univ := eq_univ_of_card _ (by rw [Fintype.card_fin]; exact full)
  have present : M l y ∈ Y.image (N l) := hh.symm ▸ mem_univ _
  obtain ⟨t,ht,te⟩ := mem_image.mp present
  rcases mem_insert.mp ht with rfl | ht
  · exact te.symm
  have e : M l t = M l y := by simpa [N,marked,(mem_filter.mp ht).2] using te
  have := (hr l hl).2 _ ht _ hy e
  simpa [marked,(mem_filter.mp hz).2] using e.symm.trans this

theorem MarkOK.single (hr : MarkOK X C M s true r) (hl : l ∈ C)
    (hz : z ∈ shore X s false) (hy : y ∈ shore X s true) (sy : y ∈ Singles X (M l)) :
    y ∈ Singles (insert z (shore X s true)) (marked M s true r l) := by
  have uniq (w) (hw : w ∈ insert z (shore X s true))
      (e : marked M s true r l w = marked M s true r l y) : w = y := by
    obtain ⟨hy',single⟩ := mem_singles.mp sy
    rcases mem_insert.mp hw with rfl | hw
    · have eq : M l (r l) = M l y := by
        simpa [marked,(mem_filter.mp hz).2,(mem_filter.mp hy).2] using e
      have hrl : r l ∈ shore X s false := (hr l hl).1
      have := single (r l) (mem_filter.mp hrl).1 y hy' eq rfl
      have off : s (r l) = false := (mem_filter.mp hrl).2
      rw [this,(mem_filter.mp hy).2] at off
      contradiction
    · exact single w (mem_filter.mp hw).1 y hy'
        (by simpa [marked,(mem_filter.mp hw).2,(mem_filter.mp hy).2] using e) rfl
  exact mem_singles.mpr ⟨mem_insert_of_mem hy,fun p hp q hq pe qe =>
    (uniq p hp pe).trans (uniq q hq qe).symm⟩

theorem MarkOK.losses (hr : MarkOK X C M s true r) (sub : J ⊆ C)
    (hz : z ∈ shore X s false) (ok : Compatible X J M)
    (bad : ¬ Compatible (insert z (shore X s true)) J (marked M s true r)) :
    ∃ l ∈ J, ∃ m ∈ J, l ≠ m ∧
      ((insert z (shore X s true)).image (marked M s true r l)).card ≠ 4 ∧
      ((insert z (shore X s true)).image (marked M s true r m)).card ≠ 4 := by
  let Y := insert z (shore X s true)
  let N := marked M s true r
  have zin : z ∈ X := (mem_filter.mp hz).1
  have incl : Y ⊆ X := insert_subset zin (filter_subset _ _)
  have rmem (l) (hl : l ∈ J) : r l ∈ shore X s false := (hr l (sub hl)).1
  have donor (l) : M l (r l) = N l z := by simp [N,marked,(mem_filter.mp hz).2]
  have miss : ∃ l ∈ J, ∃ m ∈ J, ¬ ∃ y ∈ X, M l y = N l z ∧ M m y = N m z := by
    by_contra! h
    apply bad
    refine marker_of_intersect zin incl ?_ ok ?_
    · intro l _ y hy yz
      simp [marked,(mem_filter.mp ((mem_insert.mp hy).resolve_left yz)).2]
    · intro l hl _ m hm _
      exact h l hl m hm
  obtain ⟨l,hl,m,hm,apart⟩ := miss
  have xl := (mem_filter.mp (rmem l hl)).1
  have xm := (mem_filter.mp (rmem m hm)).1
  refine ⟨l,hl,m,hm,?_,?_,?_⟩
  · rintro rfl
    exact apart ⟨r l,xl,donor _,donor _⟩
  · intro full
    exact apart ⟨r m,xm,hr.outside_value (sub hl) hz full (rmem m hm),donor _⟩
  · intro full
    exact apart ⟨r l,xl,donor _,hr.outside_value (sub hm) hz full (rmem l hl)⟩

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Inside -/

/-!
Project the three exterior columns onto one cell at a time.
Two columns always work by projection. A failure on three would
contradict the count of available singleton positions.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} [DecidableEq α] [DecidableEq β] {X : Finset α}
  {C : Finset β} {M : β → α → Fin 4} {i j g l : β} {x y z : α} {r : β → α}

def exterior (C : Finset β) (i j g : β) := C \ {i,j,g}

namespace Core
variable (c : Core X C M i j g)

include c

omit [DecidableEq α] in
theorem three (six : C.card = 6) : (exterior C i j g).card = 3 := by
  have sub : ({i,j,g} : Finset β) ⊆ C :=
    insert_subset c.hi (insert_subset c.hj (singleton_subset_iff.mpr c.hg))
  have card : ({i,j,g} : Finset β).card = 3 := by simp [c.ji.symm,c.gi.symm,c.jg]
  rw [exterior,card_sdiff_of_subset sub,six,card]

omit [DecidableEq α] in
theorem omissions (h : First X C M) (hx : x ∈ X) :
    Frequent X C M (cell (M i) (M j) x) (exterior C i j g) := by
  refine ⟨sdiff_subset,?_⟩
  intro l hl
  obtain ⟨hl,off⟩ := mem_sdiff.mp hl
  simp only [mem_insert,mem_singleton,not_or] at off
  exact c.chart.force hx (mem_erase.mpr ⟨Ne.symm off.1,c.hi⟩)
    (mem_erase.mpr ⟨Ne.symm off.2.1,c.hj⟩) (mem_erase.mpr ⟨Ne.symm off.2.2,c.hg⟩) (h.erase hl)

omit [DecidableEq α] in
theorem on_cell (hx : x ∈ X) (hy : y ∈ shore X (cell (M i) (M j) x) true)
    (hl : l ∈ ({i,j,g} : Finset β)) : M l y = M l x := by
  obtain ⟨hy,e⟩ := mem_filter.mp hy
  simp only [mem_insert,mem_singleton] at hl
  rcases hl with rfl | rfl | rfl
  · exact (mem_cell.mp e).1
  · exact (mem_cell.mp e).2
  obtain ⟨_,_,q⟩ := c.chart
  exact q.same hx hy e

omit [DecidableEq α] in
theorem gaps (h : First X C M) (hx : x ∈ X)
    (big : 2 ≤ (shore X (cell (M i) (M j) x) true).card)
    (hy : y ∈ shore X (cell (M i) (M j) x) true) :
    ∃ l ∈ exterior C i j g, y ∈ Singles X (M l) := by
  obtain ⟨l,hl,e⟩ := h.covered (mem_filter.mp hy).1
  refine ⟨l,mem_sdiff.mpr ⟨hl,?_⟩,e⟩
  intro bad
  obtain ⟨t,ht,ty⟩ := exists_mem_ne big y
  have eq := (c.on_cell hx ht bad).trans (c.on_cell hx hy bad).symm
  exact ty ((mem_singles.mp e).2 t (mem_filter.mp ht).1 y (mem_filter.mp hy).1 eq rfl)

theorem inside (h : First X C M) (six : C.card = 6) (hx : x ∈ X)
    (hz : z ∈ shore X (cell (M i) (M j) x) false)
    (hr : MarkOK X C M (cell (M i) (M j) x) true r) :
    Compatible (insert z (shore X (cell (M i) (M j) x) true)) (exterior C i j g)
      (marked M (cell (M i) (M j) x) true r) := by
  let s := cell (M i) (M j) x
  let W := shore X s true
  let Y := insert z W
  let J := exterior C i j g
  let N := marked M s true r
  have sub : J ⊆ C := sdiff_subset
  have size : J.card = 3 := c.three six
  have ok (l) (hl : l ∈ J) : Compatible Y (J.erase l) N := by
    have exposed := (c.omissions h hx).2 l hl
    have mark : MarkOK X (C.erase l) M s true r :=
      fun k hk => hr k (mem_erase.mp hk).2
    have proj := marked_project (b := true) hz mark exposed
    exact proj.restrict (Subset.refl _) (fun _ hk =>
      mem_erase.mpr ⟨(mem_erase.mp hk).1,sub (mem_erase.mp hk).2⟩)
  by_contra bad
  obtain ⟨l,hl,m,hm,ne,loss,loss'⟩ :=
    hr.losses sub hz (h.test J sub (by omega)) bad
  obtain ⟨a,b,ab,na,nb⟩ := essential_states bad (ok l hl)
  have n : 4 ≤ Y.card := le_trans (Nat.le_add_left _ _) (four_nongaps ab na nb)
  have big : 2 ≤ W.card := by
    have le : Y.card ≤ W.card + 1 := card_insert_le _ _
    omega
  refine triple_count size (mem_insert_self z W) bad ok ?_ hl hm ne loss loss'
  intro y hy yz
  have yw : y ∈ W := (mem_insert.mp hy).resolve_left yz
  obtain ⟨k,hk,sg⟩ := c.gaps h hx big yw
  exact ⟨k,hk,hr.single (sub hk) hz yw sg⟩

theorem get_inside (h : First X C M) (six : C.card = 6) (hx : x ∈ X) :
    ∃ z ∈ shore X (cell (M i) (M j) x) false,
    ∃ r, MarkOK X C M (cell (M i) (M j) x) true r ∧
    Compatible (insert z (shore X (cell (M i) (M j) x) true)) (exterior C i j g)
      (marked M (cell (M i) (M j) x) true r) := by
  obtain ⟨_,_,q⟩ := c.chart
  obtain ⟨z,hz⟩ := card_pos.mp (lt_of_lt_of_le (by decide : 0 < 5) (q.other_rows hx))
  obtain ⟨r,hr⟩ := pick_mark (b := true) hz (c.omissions h hx) (by rw [c.three six]; decide)
  exact ⟨z,hz,r,hr,c.inside h six hx hz hr⟩

end Core
#print axioms Core.get_inside
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## SixShapes -/

/-!
The three separating cuts on the six rows are determined by one bit.
The finite calculations here are proved by kernel reduction.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states
namespace SixShapes

abbrev Bits := Fin 6 → Bool
abbrev Pattern := Fin 6 → Fin 4

def sel (p : Pattern) (d f : Bool) : Bits :=
  fun u => if p u = 0 then true else if p u = 1 then false else if p u = 2 then d else f

def edgeI (n : Fin 3) (d : Bool) : Bits := sel ipat d (if n = 2 then !d else d)
def edgeH (n : Fin 3) (d : Bool) : Bits := sel (hpat n) (!d) (!d)
def edgeG (n : Fin 3) (d : Bool) : Bits := sel (gpat n) d (if n = 1 then !d else d)

abbrev Agree (s t : Bits) : Prop :=
  (∀ u, s u = true → t u = true) ∨ (∀ u, s u = true → t u = false) ∨
  (∀ u, s u = false → t u = true) ∨ (∀ u, s u = false → t u = false)

theorem agree_of_noncross {s t : Bits} (h : Noncross univ s t) : Agree s t := by
  by_contra hn
  unfold Agree at hn
  push Not at hn
  obtain ⟨⟨y,sy,ty⟩,⟨x,sx,tx⟩,⟨w,sw,tw⟩,⟨z,sz,tz⟩⟩ := hn
  simp at tx ty tz tw
  exact h x (mem_univ _) y (mem_univ _) z (mem_univ _) w (mem_univ _) sx sy sz sw tx ty tz tw

theorem noncross_of_agree {s t : Bits} (h : Agree s t) : Noncross univ s t := by
  intro x _ y _ z _ w _ sx sy sz sw tx ty tz tw
  rcases h with h | h | h | h
  · exact Bool.noConfusion (ty.symm.trans (h y sy))
  · exact Bool.noConfusion (tx.symm.trans (h x sx))
  · exact Bool.noConfusion (tw.symm.trans (h w sw))
  · exact Bool.noConfusion (tz.symm.trans (h z sz))

abbrev Same (s t : Bits) : Prop := (∀ u, s u = t u) ∨ (∀ u, s u = !(t u))
abbrev Short (s : Bits) : Prop := ∃ b : Bool, ∀ u v, s u = b → s v = b → u = v
abbrev Member (n : Fin 3) (d : Bool) (s : Bits) : Prop :=
  Short s ∨ Same s (edgeI n d) ∨ Same s (edgeH n d) ∨ Same s (edgeG n d)

abbrev SingleEnds (p : Pattern) : Prop :=
  ∀ u v, p u = p v → p v ≠ 0 → p v ≠ 1 → u = v

set_option synthInstance.maxSize 4096
set_option synthInstance.maxHeartbeats 800000

theorem ends : ∀ n : Fin 3, SingleEnds ipat ∧ SingleEnds (hpat n) ∧ SingleEnds (gpat n) :=
  by decide

set_option maxHeartbeats 2000000 in
set_option maxRecDepth 8192 in
theorem determine : ∀ (n : Fin 3) (d f x y z w : Bool),
    let i := sel ipat d f
    let h := sel (hpat n) x y
    let g := sel (gpat n) z w
    Agree i h → Agree i g → Agree h g →
      (∀ u, i u = edgeI n d u) ∧ (∀ u, h u = edgeH n d u) ∧ (∀ u, g u = edgeG n d u) := by
  decide

set_option maxHeartbeats 3000000 in
set_option maxRecDepth 8192 in
theorem maximal : ∀ (n : Fin 3) (d a b c e f g : Bool),
    let s : Bits := ![a,b,c,e,f,g]
    Agree s (edgeI n d) → Agree s (edgeH n d) → Agree s (edgeG n d) →
    Member n d s := by
  decide

theorem maximal' (n : Fin 3) (d : Bool) (s : Bits)
    (hi : Noncross univ s (edgeI n d))
    (hh : Noncross univ s (edgeH n d))
    (hg : Noncross univ s (edgeG n d)) :
    Member n d s := by
  have eq : (![s 0,s 1,s 2,s 3,s 4,s 5] : Bits) = s := by
    funext u
    fin_cases u <;> rfl
  have h := maximal n d (s 0) (s 1) (s 2) (s 3) (s 4) (s 5)
  simp only [eq] at h
  exact h (agree_of_noncross hi) (agree_of_noncross hh) (agree_of_noncross hg)

theorem same_left {s t u : Bits} (h : Same s t) (hn : Noncross univ t u) :
    Noncross univ s u := by
  rcases h with e | e
  · rwa [funext e]
  intro a ha b hb c hc d hd sa sb sc sd ua ub uc ud
  rw [e] at sa sb sc sd
  exact hn c hc d hd a ha b hb (by simpa using sc) (by simpa using sd)
    (by simpa using sa) (by simpa using sb) uc ud ua ub

theorem same_right {s t u : Bits} (h : Same s t) (hn : Noncross univ u t) :
    Noncross univ u s := by
  rcases h with e | e
  · rwa [funext e]
  intro a ha b hb c hc d hd ua ub uc ud sa sb sc sd
  rw [e] at sa sb sc sd
  exact hn b hb a ha d hd c hc ub ua ud uc
    (by simpa using sb) (by simpa using sa) (by simpa using sd) (by simpa using sc)

#print axioms determine
#print axioms maximal

end SixShapes
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Central -/

/-!
Project the cuts onto six representatives. The three core separators in
any display determine an orientation bit. Every pair of columns can be
handled with the same bit, so a single choice works for all columns.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G L : α → Fin 4} {x y : α}
  {n : Fin 3} {r : Fin 6 → α} {C D : Finset β} {M : β → α → Fin 4} {i j g : β}
  {s t : α → Bool} {F : Set (α → Bool)}

theorem Noncross.symm (h : Noncross X s t) : Noncross X t s := by
  intro a ha b hb c hc d hd ta tb tc td sa sb sc sd
  exact h a ha c hc b hb d hd sa sc sb sd ta tc tb td

theorem Noncross.six (h : Noncross X s t) (live : ∀ u, r u ∈ X) :
    Noncross univ (s ∘ r) (t ∘ r) := by
  intro a _ b _ c _ d _
  exact h _ (live a) _ (live b) _ (live c) _ (live d)

namespace SixShapes

def Fits (n : Fin 3) (d : Bool) (u : Bits) : Prop :=
  Noncross univ u (edgeI n d) ∧ Noncross univ u (edgeH n d) ∧ Noncross univ u (edgeG n d)

theorem Fits.pair {d : Bool} {u v : Bits}
    (hu : Fits n d u) (hv : Fits n d v) : Noncross univ u v := by
  rcases maximal' n d v hv.1 hv.2.1 hv.2.2 with ht | h | h | h
  · obtain ⟨b,hb⟩ := ht
    exact thin_noncross_right ⟨b,fun x _ y _ => hb x y⟩
  · exact same_right h hu.1
  · exact same_right h hu.2.1
  · exact same_right h hu.2.2

theorem selector {p : Pattern} (live : ∀ u, r u ∈ X)
    (read : Reads I r p) (ends : SingleEnds p) (disp : Bridge.Displays X F I) :
    ∃ a b, ∃ t ∈ F, t ∘ r = sel p a b := by
  classical
  obtain ⟨e,inj,eq⟩ := read
  obtain ⟨t,ht,sep⟩ := disp (e 0) (e 1) (fun h => (by decide : (0 : Fin 4) ≠ 1) (inj h))
  let value := fun k => decide (∃ u, p u = k ∧ t (r u) = true)
  have get {k} (zero : k ≠ 0) (one : k ≠ 1) {u} (h : p u = k) : t (r u) = value k := by
    have e : (∃ v, p v = k ∧ t (r v) = true) ↔ t (r u) = true := by
      constructor
      · rintro ⟨v,hv,vt⟩
        have vu := ends v u (hv.trans h.symm) (by rwa [h]) (by rwa [h])
        rwa [← vu]
      exact fun he => ⟨u,h,he⟩
    simp [value,e]
  refine ⟨value 2,value 3,t,ht,?_⟩
  funext u
  change t (r u) = _
  by_cases zero : p u = 0
  · exact ((sep _ (live u)).1 (by rw [eq,zero])).trans (by simp [sel,zero])
  by_cases one : p u = 1
  · exact ((sep _ (live u)).2 (by rw [eq,one])).trans (by simp [sel,one])
  by_cases two : p u = 2
  · simpa [sel,two] using get (by decide) (by decide) two
  have three : p u = 3 := by omega
  simpa [sel,three] using get (by decide) (by decide) three

end SixShapes

open SixShapes

def Accepts (X : Finset α) (I H G : α → Fin 4) (n : Fin 3) (r : Fin 6 → α)
    (d : Bool) (L : α → Fin 4) : Prop :=
  ∀ a b, a ≠ b → ∃ s, Separates X L a b s ∧ Clear X I s ∧ Clear X H s ∧
    Clear X G s ∧ Fits n d (s ∘ r)

namespace Chart

theorem orientation (q : Chart X I H G n r)
    (nc : ∀ s ∈ F, ∀ t ∈ F, Noncross X s t)
    (di : Bridge.Displays X F I) (dh : Bridge.Displays X F H) (dg : Bridge.Displays X F G) :
    ∃ d, ∀ s ∈ F, Fits n d (s ∘ r) := by
  obtain ⟨ei,eh,eg⟩ := ends n
  obtain ⟨d,f,a,ha,A⟩ := selector q.live q.iread ei di
  obtain ⟨x,y,b,hb,B⟩ := selector q.live q.hread eh dh
  obtain ⟨z,w,c,hc,E⟩ := selector q.live q.gread eg dg
  have ab := agree_of_noncross ((nc a ha b hb).six q.live)
  have ac := agree_of_noncross ((nc a ha c hc).six q.live)
  have bc := agree_of_noncross ((nc b hb c hc).six q.live)
  rw [A,B] at ab
  rw [A,E] at ac
  rw [B,E] at bc
  obtain ⟨h₁,h₂,h₃⟩ := determine n d f x y z w ab ac bc
  refine ⟨d,fun s hs => ?_⟩
  unfold Fits
  rw [← funext h₁,← funext h₂,← funext h₃,← A,← B,← E]
  exact ⟨(nc s hs a ha).six q.live,(nc s hs b hb).six q.live,(nc s hs c hc).six q.live⟩

theorem accepts (q : Chart X (M i) (M j) (M g) n r)
    (hi : i ∈ D) (hj : j ∈ D) (hg : g ∈ D) (good : Compatible X D M) :
    ∃ d, ∀ l ∈ D, Accepts X (M i) (M j) (M g) n r d (M l) := by
  obtain ⟨F,nc,disp⟩ := good
  obtain ⟨d,hd⟩ := q.orientation nc (disp i hi) (disp j hj) (disp g hg)
  refine ⟨d,?_⟩
  intro l hl a b ab
  obtain ⟨s,hs,sep⟩ := disp l hl a b ab
  have ex : Exposes X D M s := ⟨F,hs,nc,disp⟩
  exact ⟨s,sep,ex.clear hi,ex.clear hj,ex.clear hg,hd _ hs⟩

theorem common (q : Chart X (M i) (M j) (M g) n r)
    (test : LocalTest X C M 5) (hi : i ∈ C) (hj : j ∈ C) (hg : g ∈ C) :
    ∃ d, ∀ l ∈ C, Accepts X (M i) (M j) (M g) n r d (M l) := by
  classical
  by_contra! h
  obtain ⟨l,hl,no⟩ := h false
  obtain ⟨m,hm,no'⟩ := h true
  let D : Finset β := {i,j,g,l,m}
  have sub : D ⊆ C := insert_subset hi (insert_subset hj (insert_subset hg
    (insert_subset hl (singleton_subset_iff.mpr hm))))
  have few : D.card ≤ 5 := by
    have := card_insert_le i ({j,g,l,m} : Finset β)
    have := card_insert_le j ({g,l,m} : Finset β)
    have := card_insert_le g ({l,m} : Finset β)
    have := card_insert_le l ({m} : Finset β)
    have := card_singleton m
    unfold D
    omega
  obtain ⟨d,yes⟩ := q.accepts (D := D) (by simp [D]) (by simp [D]) (by simp [D]) (test D sub few)
  cases d
  · exact no (yes l (by simp [D]))
  · exact no' (yes m (by simp [D]))

end Chart
#print axioms Chart.common
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## LocalCuts -/

/-!
Support every separation in which one state is confined to the cell.
Each such separator can be made constant on the complement of the cell.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4} {x y z : α}
  {n : Fin 3} {r : Fin 6 → α} {C : Finset β} {M : β → α → Fin 4} {i j g : β}
  {s t u : α → Bool}

def Flat (X : Finset α) (s : α → Bool) (b : Bool) (t : α → Bool) : Prop :=
  ∀ x ∈ X, ∀ y ∈ X, s x = b → s y = b → t x = t y

theorem Flat.noncross (h : Flat X s true t) (k : Flat X s false u) : Noncross X t u := by
  intro a ha b hb c hc d hd ta tb tc td ua ub uc ud
  have inside {p q : α} (hp : p ∈ X) (hq : q ∈ X) (up : u p = true) (uq : u q = false) :
      s p = true ∨ s q = true := by
    by_contra! no
    simp at no
    have := k p hp q hq no.1 no.2
    simp [up,uq] at this
  rcases inside ha hb ua ub with e | e <;> rcases inside hc hd uc ud with f | f
  · exact Bool.noConfusion (ta.symm.trans ((h _ ha _ hc e f).trans tc))
  · exact Bool.noConfusion (ta.symm.trans ((h _ ha _ hd e f).trans td))
  · exact Bool.noConfusion (tb.symm.trans ((h _ hb _ hc e f).trans tc))
  · exact Bool.noConfusion (tb.symm.trans ((h _ hb _ hd e f).trans td))

theorem Flat.other (h : Flat X (cell I H x) false s)
    (ne : cell I H x ≠ cell I H y) : Flat X (cell I H y) true s := by
  have off (w) (e : cell I H y w = true) : cell I H x w = false := by
    cases ex : cell I H x w
    · rfl
    exact (ne ((cell_eq ex).symm.trans (cell_eq e))).elim
  exact fun a ha b hb ea eb => h a ha b hb (off _ ea) (off _ eb)

structure LocalCuts (X : Finset α) (C : Finset β) (M : β → α → Fin 4)
    (s : α → Bool) (F : Set (α → Bool)) : Prop where
  nc : ∀ t ∈ F, ∀ u ∈ F, Noncross X t u
  flat : ∀ t ∈ F, Flat X s false t
  supports : ∀ l ∈ C, ∀ a b, a ≠ b → (∀ w ∈ X, M l w = a → s w = true) →
    ∃ t ∈ F, Separates X (M l) a b t

theorem Core.local_cuts [DecidableEq α] [DecidableEq β] (c : Core X C M i j g)
    (h : First X C M) (six : C.card = 6) (hx : x ∈ X) :
    ∃ F, LocalCuts X C M (cell (M i) (M j) x) F := by
  obtain ⟨z,hz,rep,mark,D,nc,disp⟩ := c.get_inside h six hx
  let s := cell (M i) (M j) x
  let Y := insert z (shore X s true)
  let f := Gluing.project z s true
  let F : Set (α → Bool) := {q | ∃ l ∈ Two.closed Y D, q = l ∘ f}
  have value : s z = false := (mem_filter.mp hz).2
  have fy (u) (hu : u ∈ X) : f u ∈ Y := Joining.mem_marked hu
  refine ⟨F,?_,?_,?_⟩
  · rintro _ ⟨q,hq,rfl⟩ _ ⟨l,hl,rfl⟩ a ha b hb p hp w hw
    exact Two.noncross nc q hq l hl _ (fy _ ha) _ (fy _ hb) _ (fy _ hp) _ (fy _ hw)
  · rintro _ ⟨q,_,rfl⟩ a _ b _ ea eb
    change q (Gluing.project z s true a) = q (Gluing.project z s true b)
    change s a = false at ea
    change s b = false at eb
    simp [Gluing.project,ea,eb]
  · intro l hl a b ne inside
    by_cases ha : ∃ p ∈ X, M l p = a
    case neg =>
      refine ⟨fun _ => false,⟨fun _ => false,Or.inr ⟨true,?_⟩,rfl⟩,?_⟩
      · intro _ _ _ _ e
        contradiction
      exact fun w hw => ⟨fun e => (ha ⟨w,hw,e⟩).elim,fun _ => rfl⟩
    by_cases hb : ∃ q ∈ shore X s true, M l q = b
    case neg =>
      refine ⟨s,⟨Gluing.apart z,Or.inr ⟨false,?_⟩,?_⟩,?_⟩
      · intro p _ q _ ep eq
        simp [Gluing.apart] at ep eq
        exact ep.trans eq.symm
      · funext p
        by_cases pz : p = z
        · simp [f,Gluing.apart,Gluing.project,pz,value]
        cases e : s p <;> simp [f,Gluing.apart,Gluing.project,e,pz]
      · intro p hp
        refine ⟨inside p hp,fun e => ?_⟩
        cases ep : s p
        · rfl
        exact (hb ⟨p,mem_filter.mpr ⟨hp,ep⟩,e⟩).elim
    obtain ⟨p,hp,pa⟩ := ha
    have ps : p ∈ shore X s true := mem_filter.mpr ⟨hp,inside _ hp pa⟩
    have ext : l ∈ exterior C i j g := by
      refine mem_sdiff.mpr ⟨hl,?_⟩
      intro core
      obtain ⟨q,hq,qb⟩ := hb
      exact ne (pa.symm.trans ((c.on_cell hx ps core).trans ((c.on_cell hx hq core).symm.trans qb)))
    obtain ⟨l',hl',sep⟩ := disp l ext a b ne
    refine ⟨l' ∘ f,⟨l',Or.inl (Or.inl hl'),rfl⟩,?_⟩
    intro w hw
    exact ⟨fun e => (sep _ (fy w hw)).1
      (Joining.value (d := true) value mark hl (fun _ => ⟨p,ps,pa⟩) hw e),
      fun e => (sep _ (fy w hw)).2 (Joining.value (d := true) value mark hl (fun _ => hb) hw e)⟩

end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## Assemble -/

/-!
Glue a common set of cuts between cells to the local cuts within cells.
A separator which divides a cell can be replaced by a local separator.
-/
open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

variable {α β : Type} {X : Finset α} {I H G : α → Fin 4} {x y : α}
  {n : Fin 3} {r : Fin 6 → α} {C : Finset β} {M : β → α → Fin 4} {i j g : β}
  {s t : α → Bool} {d : Bool}

def Level (X : Finset α) (I H : α → Fin 4) (s : α → Bool) : Prop :=
  ∀ x ∈ X, ∀ y ∈ X, cell I H x y = true → s x = s y

theorem Level.flat (h : Level X I H s) (hx : x ∈ X) :
    Flat X (cell I H x) true s :=
  fun _ hu _ hv eu ev => (h x hx _ hu eu).symm.trans (h x hx _ hv ev)

theorem Chart.central (q : Chart X I H G n r)
    (hs : Level X I H s) (ht : Level X I H t)
    (fs : SixShapes.Fits n d (s ∘ r)) (ft : SixShapes.Fits n d (t ∘ r)) :
    Noncross X s t := by
  have move (u) (hu : u ∈ X) : ∃ k, (s ∘ r) k = s u ∧ (t ∘ r) k = t u := by
    obtain ⟨k,iu,hu',_⟩ := q.all _ hu
    have e : cell I H (r k) u = true := mem_cell.mpr ⟨iu,hu'⟩
    exact ⟨k,hs _ (q.live k) _ hu e,ht _ (q.live k) _ hu e⟩
  intro a ha b hb c hc e he sa sb sc se ta tb tc te
  obtain ⟨k,ks,kt⟩ := move a ha
  obtain ⟨l,ls,lt⟩ := move b hb
  obtain ⟨m,ms,mt⟩ := move c hc
  obtain ⟨p,ps,pt⟩ := move e he
  exact fs.pair ft k (mem_univ _) l (mem_univ _) m (mem_univ _) p (mem_univ _)
    (ks.trans sa) (ls.trans sb) (ms.trans sc) (ps.trans se)
    (kt.trans ta) (lt.trans tb) (mt.trans tc) (pt.trans te)

theorem Chart.assemble (q : Chart X I H G n r)
    (ready : ∀ l ∈ C, Accepts X I H G n r d (M l))
    (localF : ∀ x ∈ X, ∃ F, LocalCuts X C M (cell I H x) F) :
    Compatible X C M := by
  classical
  have byCell (u : α → Bool) (hu : ∃ x ∈ X, u = cell I H x) :
      ∃ F, LocalCuts X C M u F := by
    obtain ⟨x,hx,rfl⟩ := hu
    exact localF x hx
  choose! A hA using byCell
  have localA (x) (hx : x ∈ X) : LocalCuts X C M (cell I H x) (A (cell I H x)) :=
    hA _ ⟨x,hx,rfl⟩
  let U : Set (α → Bool) := {u | (Level X I H u ∧ SixShapes.Fits n d (u ∘ r)) ∨
    ∃ x ∈ X, u ∈ A (cell I H x)}
  have nc : ∀ u ∈ U, ∀ v ∈ U, Noncross X u v := by
    rintro u (⟨lu,fu⟩ | ⟨x,hx,xu⟩) v (⟨lv,fv⟩ | ⟨y,hy,yv⟩)
    · exact q.central lu lv fu fv
    · exact (lu.flat hy).noncross ((localA _ hy).flat v yv)
    · exact ((lv.flat hx).noncross ((localA _ hx).flat u xu)).symm
    · by_cases eq : cell I H x = cell I H y
      · rw [eq] at xu
        exact (localA _ hy).nc u xu v yv
      exact (((localA _ hx).flat u xu).other eq).noncross ((localA _ hy).flat v yv)
  refine ⟨Two.closed X U,Two.noncross nc,?_⟩
  intro l hl a b ab
  obtain ⟨s,sep,ci,ch,cg,fit⟩ := ready l hl a b ab
  by_cases lev : Level X I H s
  · exact ⟨s,Or.inl (Or.inl (Or.inl ⟨lev,fit⟩)),sep⟩
  unfold Level at lev
  push Not at lev
  obtain ⟨x,hx,y,hy,xy,diff⟩ := lev
  have flat := q.outside ci ch cg hx hx hy (cell_center _ _ _) xy diff
  by_cases all : ∀ z ∈ X, cell I H x z = false → s z = false
  · have inA (z) (hz : z ∈ X) (e : M l z = a) : cell I H x z = true := by
      cases eq : cell I H x z
      · exact Bool.noConfusion ((all _ hz eq).symm.trans ((sep z hz).1 e))
      · rfl
    obtain ⟨t,ht,st⟩ := (localA x hx).supports l hl a b ab inA
    exact ⟨t,Or.inl (Or.inl (Or.inr ⟨x,hx,ht⟩)),st⟩
  push Not at all
  obtain ⟨z,hz,off,sz⟩ := all
  have inB (w) (hw : w ∈ X) (e : M l w = b) : cell I H x w = true := by
    cases eq : cell I H x w
    · exact (sz ((flat z hz w hw off eq).trans ((sep w hw).2 e))).elim
    · rfl
  obtain ⟨t,ht,st⟩ := (localA x hx).supports l hl b a ab.symm inB
  have tu : t ∈ U := Or.inr ⟨x,hx,ht⟩
  refine ⟨fun z => !(t z),Or.inl (Or.inr (by simpa using tu)),?_⟩
  intro w hw
  constructor
  · intro e
    simp [(st w hw).2 e]
  · intro e
    simp [(st w hw).1 e]

theorem Core.impossible (c : Core X C M i j g) (h : First X C M) (six : C.card = 6) : False := by
  classical
  obtain ⟨n,r,q⟩ := c.chart
  obtain ⟨d,hd⟩ := q.common h.test c.hi c.hj c.hg
  exact h.bad (q.assemble hd (fun _ hx => c.local_cuts h six hx))

theorem First.at_most_eight (h : First X C M) (he : EightTest) : X.card ≤ 8 := by
  by_contra! hn
  obtain ⟨six,i,j,g,c⟩ := h.six he hn
  exact c.impossible h six

#print axioms First.at_most_eight
end Bio.perfect_phylogeny_local_obstructions_four_states

/-! ## EightOnly -/

/-!
The four-state locality threshold reduces to one dimension of the
minimal-cover calculation, with eight rows. No finite search results
are declared as axioms. The premise is external to this development.
-/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states

/-- All the displayed companions of a pivot are eligible, without
a restriction on rank. A cover of size four has five columns with
the pivot included. -/
def EightCoverCheck : Prop :=
  ∀ (p : Fin 8 → Fin 4) (A : Finset (Fin 8 → Fin 4)),
    Cover.SearchCover (fun _ => 0) p A →
    A.card ≤ 4 ∧ (A.card = 4 → (univ.image p).card = 4)

theorem EightCoverCheck.arity (check : EightCoverCheck) : EightTest := by
  by_contra fail
  obtain ⟨p,A,hp,hA,h⟩ := Cover.eight_iff.mp fail
  exact (by omega : (univ.image p).card ≠ 4) ((check p A h).2 hA)

theorem First.on_eight {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4}
    (h : First X C M) (small : X.card ≤ 8) :
    ∃ B : Finset (Fin 8 → Fin 4), B.card = C.card ∧ Cover.Obstruction univ B id := by
  classical
  have hc := h.size
  obtain ⟨j,hj⟩ := card_pos.mp (show 0 < C.card by omega)
  have nx := four_taxa h.bad (h.erase hj)
  obtain ⟨r,e,re⟩ := repeat_indices (card_pos.mp (show 0 < X.card by omega)) small
  let N := fun (l : β) (z : Fin 8) => M l (r z)
  have obs : Cover.Obstruction univ C N := by
    constructor
    · intro yes
      apply h.bad
      refine yes.pullback (fun x => ⟨e x,mem_univ _⟩) (fun i => i) ?_
      intro i x
      simp [N,re]
    · intro i hi
      exact (h.erase hi).pullback (fun x => r x) (fun j => j) (fun _ _ => rfl)
  obtain ⟨ho,size⟩ := obs.columns
  exact ⟨_,size,ho⟩

/-- This unconditional reduction pinpoints what a failure would imply
on eight taxa. The first disjunct concerns deficient arity, the second
a five-local obstruction. -/
theorem eight_only_reduction (bad : ¬ TreeSufficient 5) :
    ∃ (p : Fin 8 → Fin 4) (A : Finset (Fin 8 → Fin 4)),
      Cover.SearchCover (fun _ => 0) p A ∧
        ((A.card = 4 ∧ (univ.image p).card ≤ 3) ∨ (5 ≤ A.card ∧ A.card ≤ 8)) := by
  classical
  by_cases he : EightTest
  case neg =>
    obtain ⟨p,A,hp,hA,h⟩ := Cover.eight_iff.mp he
    exact ⟨p,A,h,.inl ⟨hA,hp⟩⟩
  by_contra no
  apply bad
  apply (tree_threshold_iff _).mpr
  intro α β X C M
  constructor
  · exact fun works _ sub _ => works.restrict (Subset.refl _) sub
  intro test
  by_contra fail
  obtain ⟨Y,_,D,_,N,h⟩ := minimal_failure test fail
  obtain ⟨B,card,ho⟩ := h.on_eight (h.at_most_eight he)
  have low := h.size
  have high := h.small_columns
  obtain ⟨p,hp⟩ := card_pos.mp (show 0 < B.card by omega)
  have := card_erase_add_one hp
  exact no ⟨p,B.erase p,ho.choose_pivot hp (fun _ _ => le_rfl),.inr ⟨by omega,by omega⟩⟩

/-- The upper bound is conditional on the explicit eight-taxon check.
The lower bound is independent of it. -/
theorem threshold_on_eight (check : EightCoverCheck) :
    TreeSufficient 5 ∧ ∀ k, TreeSufficient k → 5 ≤ k := by
  refine ⟨?_,fun k h => lower_bound k ((tree_threshold_iff _).mp h)⟩
  by_contra fail
  obtain ⟨p,A,h,viol⟩ := eight_only_reduction fail
  obtain ⟨le,full⟩ := check p A h
  rcases viol with ⟨e,lt⟩ | ⟨ge,_⟩
  · have := full e
    omega
  · omega

/-- The explicit eight-taxon claim can also be given directly in
terms of column-minimal obstructions, independently of the search. -/
theorem check_iff_obstructions : EightCoverCheck ↔
    ∀ B : Finset (Fin 8 → Fin 4), Cover.Obstruction univ B id →
      B.card ≤ 5 ∧ (B.card = 5 → ∀ p ∈ B, (univ.image p).card = 4) := by
  classical
  constructor
  · intro test B obs
    have size (p) (hp : p ∈ B) := test p _ (obs.choose_pivot hp (fun _ _ => le_rfl))
    constructor
    · by_contra! big
      obtain ⟨p,hp⟩ := card_pos.mp (show 0 < B.card by omega)
      have := card_erase_add_one hp
      have := (size p hp).1
      omega
    · intro eq p hp
      have := card_erase_add_one hp
      exact (size p hp).2 (by omega)
  · intro h p A search
    obtain ⟨obs,eq⟩ := search.restore
    obtain ⟨le,full⟩ := h _ obs
    exact ⟨by omega,fun he => full (by omega) p (mem_insert_self _ _)⟩

#print axioms eight_only_reduction
#print axioms threshold_on_eight
#print axioms check_iff_obstructions

end Bio.perfect_phylogeny_local_obstructions_four_states
```

### replay.log

SHA-256 `7dd37c981f8220dbf56969e36ee739a8973ba4a494222a706ab8bb1b9081ce2e`

```text
+ lean --version
Lean (version 4.33.1, x86_64-unknown-linux-gnu, commit 819816b2e0a3bf405af45ae5c7af2491d8f5bee6, Release)
+ lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o TightBase.olean TightBase.lean
'Bio.perfect_phylogeny_local_obstructions_four_states.sharp' depends on axioms: [propext, Classical.choice, Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.finite_reduction' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.seven_bound' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.eight_full' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.exact_threshold' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.compatible_iff_tree' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.bounded_iff' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.four_state_threshold' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Binary.compatible_iff_shape' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Cover.eight_iff' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Cover.twelve_iff' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.threshold_from_covers' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Binary.compute_spec' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Binary.search_iff' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Binary.obstruction_iff_mem' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Cover.obstruction_relabel' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Cover.MinimalCover.branch' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.compatible_iff_resolved' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]

real	0m8.521s
user	0m22.199s
sys	0m1.262s
+ lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o Threshold.olean Threshold.lean
'Bio.perfect_phylogeny_local_obstructions_four_states.First.cores' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.First.six' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.Core.get_inside' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.SixShapes.determine' depends on axioms: [propext]
'Bio.perfect_phylogeny_local_obstructions_four_states.SixShapes.maximal' depends on axioms: [propext]
'Bio.perfect_phylogeny_local_obstructions_four_states.Chart.common' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.First.at_most_eight' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.eight_only_reduction' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.threshold_on_eight' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.check_iff_obstructions' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]

real	0m8.195s
user	0m14.525s
sys	0m0.695s
+ echo 'Both files passed.'
Both files passed.
```
