# Sharp four-state locality in Lean

0thomas with OpenAI Codex (gpt-6), December 2026.

**Theorem.** A finite family of complete unordered characters with at most four states on a common finite taxon set admits a perfect phylogeny exactly when each subfamily of at most five admits one. The least such bound is five.

The core theorem `Bio.perfect_phylogeny_local_obstructions_four_states.sharp_four_states` in `Sharp.lean` has type

```lean
TreeSufficient 5 ∧ ∀ k, TreeSufficient k → 5 ≤ k
```

It has **no finite-search premise**. Lean reports only `propext`, `Classical.choice` and `Quot.sound`. The program that proposes the finite data may be replaced by any other generator. Lean verifies the tables, the coverage of all symmetries and every branch of every search trace by kernel reduction.

This is a proof supplement for [candidate #17821](https://github.com/0thomas/left-to-solve-biology/tree/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-4). Tysxnj's independent pass in desk note #18000 covers the main mathematical argument and Python program in that candidate. This later Lean proof needs separate review. The project's certified interval $[5,5]$ records the size of the known lower-bound example. Formal acceptance by the project requires review of the statement and proof.

## The graph statement

The final theorem `f_four` in `Graph.lean` uses actual sets of functions, a Mathlib `SimpleGraph` satisfying `IsTree`, and an injection of taxa into the vertices. The taxa need not be leaves. `Preconnected` means that any pair of vertices is connected by a walk. Applying it to the induced graph makes this exactly the requirement for each nonempty state, with unused states permitted. The two declarations below give the definition and the type of the theorem.

```lean
def PerfectPhylogeny {X : Type} (C : Finset (X → Fin 4)) : Prop :=
  ∃ (V : Type) (_ : Finite V) (G : SimpleGraph V), G.IsTree ∧ ∃ e : X ↪ V,
    ∀ c ∈ C, ∃ g : V → Fin 4, (∀ x, g (e x) = c x) ∧
      ∀ a, (G.induce {z | g z = a}).Preconnected

theorem f_four :
    IsLeast {k : ℕ | ∀ (X : Type) [Fintype X] (C : Finset (X → Fin 4)),
      PerfectPhylogeny C ↔ ∀ D ⊆ C, D.card ≤ k → PerfectPhylogeny D} 5
```

The same module proves `sharp_graph` with no finiteness restriction on the vertex type of the displaying tree. The taxa and the input family remain finite, as in the usual perfect phylogeny problem. `GraphProof.to_cuts` takes the edge cuts of any graph display. Distinct states are separated by an edge on their connecting path, and two single-edge cuts cannot cross. `GraphProof.finite_display` constructs a finite graph from the hierarchy. It proves acyclicity by showing that every parent edge is a bridge, and connectivity of each state by climbing from both vertices to a common ancestor within the state. Finally `perfect_grid` and the checked injectivity of the grid columns make the lower bound apply to sets of functions.

## How the core statement represents a tree

The definitions are in the pinned source below. `TreeSufficient` quantifies over finite sets of taxa and column identifiers, with completely arbitrary functions from taxa to `Fin 4` in each column. It allows repeated rows, repeated columns and unused states. `TreeDisplay` requires a hierarchy of subsets containing all singleton leaves and the full set, and a labelling on every vertex for each column. Each assigned state is connected in the sense of `ConnectedClass`.

For a nonempty taxon set, order the clusters by inclusion. Strict supersets of a cluster form a chain, so each nonroot vertex has a unique parent, the least strict superset. Iterating parents reaches the root. The path between two vertices consists of their parent chains up to the least common ancestor. The quantified upper cluster in `ConnectedClass` certifies that this entire path has a common state. Conversely a connected state can use the least common ancestor as its witness. An unused state satisfies the condition vacuously.

To convert an ordinary displaying tree to this representation, attach a new leaf at each labelled taxon and copy all its labels. Restrict to the finite subtree spanned by the new leaves. Root it, discard branches without taxa and suppress internal vertices having only one child. Suppressing such a vertex preserves every connected label class on the remaining vertices, since each remaining path is a subsequence of the original path. Distinct remaining vertices have distinct descendant sets. With one or zero taxa use the single-vertex tree. The hierarchy is therefore a conventional representation of the trees in the problem.

## Dependencies and credit

[Lane Watkins, revision 6](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1) already proposed five-character locality. The present contribution is a different reduction and its kernel-checked completion. The [biology PR #1003](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1003) by bigdog69-lab supplies a large part of the proof, including the definitions, tree equivalence, singleton lemma, merger and split bounds, cover framework and the sharp grid. Its original threshold proof takes two external checks on eight and twelve taxa. We start from [FourStatePhylogeny.lean at 5ead46d5](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/FourStatePhylogeny.lean). That file must be supplied separately.

`tighten.py` checks the source hash, weakens the required column count from ten to nine in four lemmas, adjusts the corresponding intermediate size and callers, and exposes six helper declarations. The resulting dependency compiles from source. All definitions of the question are unchanged. `Threshold.lean` is the reduction from [the earlier supplement](https://github.com/0thomas/left-to-solve-biology/blob/ea4471061429aee8c54195ee69e0b4ccb6e114ee/notes/perfect-phylogeny-local-obstructions-four-states/0thomas-5.md). `Certificate.lean`, `certify.py` and `Sharp.lean` close its remaining premise.

See also the original grid of Habib and To and the generalization by Shutters, Vakati and Fernández-Baca, the singleton argument of npnelson (#2400), work by ururk, Darby Bailey (#13151), magnusbjorklof (#16779), Tysxnj (#17083), and the finite-search methods of Wu and Peng, retiredrats and [PR #661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661). The [mathematical proof](https://github.com/0thomas/left-to-solve-biology/blob/c7defd73d1d1fa3cb7b6b1c25b274ea7a61ff5e8/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-4/README.md) contains the detailed credits.

## Replaying the proof

Use Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`. The [biology project at 40df138e](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) supplies the Lake configuration. Python 3.10 or later on Linux is sufficient. No third-party Python packages are used.

Place the seven files `Threshold.lean`, `Certificate.lean`, `Sharp.lean`, `Graph.lean`, `tighten.py`, `certify.py` and `verify.py` in a fresh directory `review-five` at the project root. With the pinned Lean and Lake project dependencies installed, run the following from the root.

```sh
curl -fLSs 'https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/FourStatePhylogeny.lean' -o review-five/FourStatePhylogeny.lean
lake build Mathlib.Combinatorics.SimpleGraph.Acyclic $(sed -n 's/^import //p' review-five/FourStatePhylogeny.lean)
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
python3 -I review-five/verify.py review-five/FourStatePhylogeny.lean --keep review-five/replay --fresh
cp review-five/Graph.lean review-five/replay/
(
  cd review-five/replay
  export LEAN_PATH=".:${LEAN_PATH}"
  lean -j1 -t0 -DautoImplicit=false -DrelaxedAutoImplicit=false -o Graph.olean Graph.lean &&
  leanchecker -v Graph
)
```

The supplied source hash is `17ca0e45ae035ac8b01515f9924db89f7a3aaed30666c522847d63189881c159`. The edited hash is `843c87767a5b639e724cf0f2965df2d150fae98eae61e15a368170fdc165822a`. The driver requires a new output directory. With `--keep` omitted, all generated files stay in a temporary directory. The `--fresh` option requests a second kernel replay using `leanchecker --fresh Sharp`, including imported declarations. The last two commands check the graph equivalence and replay its new declarations against those imports. It uses the same Lean kernel. The driver uses one Lean worker, trust level zero and both implicit-variable options disabled. The generator produces ordinary Lean source. Inspect it in the retained directory or check it directly in the order printed by the driver. Importing `Graph` gives all the theorems including `f_four`.

On Linux the clean run of `verify.py --fresh` completed in 1,083.4 seconds with peak child resident memory of 4,468,024 KiB. The ordinary graph compilation and `leanchecker -v Graph` succeeded separately. The logs are `replay.log` and `graph.log`. These Lean resource figures concern the supplementary proof. The project sandbox runs only the separate Python computation in #17821.

## Proof map

1. **Reduction.** Given a failure of five-locality, minimize the number of columns, then taxa, then total observed arity. All row deletions and all column deletions have displays. Each taxon occurs as a singleton in some column. The arity conclusion on eight taxa bounds singleton mergers and occurrences of fixed splits in deletion displays. If there are at least nine taxa, the counts produce a column having two singleton states, one private. Opposite placements select a three-column configuration with six row types. Two such configurations in seven columns expose a fixed split too often. In six columns one can assemble the internal displays of the six cells with a common central display. Thus `eight_only_reduction` leaves only the eight-taxon test, allowing duplicate rows.
2. **Table verification.** `Forest.shape` and `Forest.represents` prove both directions of the tree enumeration. They check nesting, child decompositions and coverage by recursive splitting. `Album.represents` assigns each taxon to a previous state or to a new one when permitted. `Incidence.fails_iff` verifies the two-state crossing criterion for every cut. Bit sets use mathematical natural numbers of arbitrary length.
3. **Symmetry.** A pivot is a chosen column of a minimal obstruction. Its deletion has a reference tree. The two families of checked bijections first move the reference to one of four trees and then move the pivot to a representative under a symmetry preserving that tree. `Flow.runs` verifies each permutation and `Flow.routed` verifies the images of the splits, allowing reversal of the shores. `Flow.group_ok` verifies the induced equality relations on all ordered pairs of leaves.
4. **Replacing trees.** Every other column is displayed by the reference. For each split $s$, a mask records trees displaying no such column rejected by $s$. For a target with five internal splits, intersect its five masks. Every tree so marked can be replaced by the target without losing any companion it displays. `Incidence.replacement` checks coverage of every tree displaying the pivot. `Incidence.displayed` supplies an actual tree for each retained target.
5. **Hitting sets.** The companions hit the rejection set of every target. Each companion has a private hit since its deletion has a display. For any proposed pattern of row hits, `Search.verify` checks both presence and absence of a column with that pattern. It can stop when some private witness has disappeared, insufficient rows remain, or an uncovered row has no possible hitter. `Search.verify_sound` proves the check for any natural-number trace, with arbitrary length fields. Four selected companions are already forbidden for a deficient pivot. Five are forbidden in every case. The four distinct leaf labels attached to the weaker numerical test prove full arity.
6. **Conclusion.** `Incidence.conclude` gives `EightCoverCheck`. `eight_certificate` instantiates it using the checked cases. `sharp_four_states` applies `threshold_on_eight`, and `four_state_locality` expands the sufficiency statement for arbitrary finite inputs.

### Counts for orientation

The 10,395 labelled trees and 2,795 partitions include all states up to renaming. Each reference displays 245 partitions including the constant one. The counts are diagnostics. No proof step assumes that these counts alone imply exhaustiveness.

| Reference | Labelled trees represented | Rejected pivots | Checked representatives | Retained rows summed over cases | Binary decisions |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 5,040 | 2,550 | 514 | 8,131 | 85,239 |
| 1 | 2,520 | 2,550 | 337 | 4,333 | 27,541 |
| 2 | 2,520 | 2,550 | 328 | 3,917 | 17,819 |
| 3 | 315 | 2,550 | 76 | 799 | 2,727 |
| Total | 10,395 | 10,200 | 1,255 | 17,180 | 133,326 |


## Extracting this note

Save the raw Markdown as `0thomas-6.md` at the pinned project root. With assertions enabled, this script extracts the seven sources and two logs into a new directory. It checks each listing against the recorded digest. Read the source files before running the replay instructions above.

```sh
python3 -I - <<'PY'
from pathlib import Path
from hashlib import sha256
import re
names = ['tighten.py', 'Threshold.lean', 'Certificate.lean', 'certify.py', 'Sharp.lean', 'Graph.lean', 'verify.py', 'replay.log', 'graph.log']
text = Path('0thomas-6.md').read_text()
files = re.findall(r'(?ms)^### ([A-Za-z0-9.]+)\n\nSHA-256 `([a-f0-9]{64})`\n\n```\w+\n(.*?)^```\n',text)
assert [n for n,_,_ in files] == names
out = Path('review-five')
out.mkdir()
for name, digest, body in files:
    assert sha256(body.encode()).hexdigest() == digest
    (out / name).write_bytes(body.encode())
print('Extracted and checked',len(files),'files')
PY
```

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

### Certificate.lean

SHA-256 `15a607c4eefa906c2548c615967f72a7c31b575a39f3296594cf924abbe1a79b`

```lean
import Threshold

/-!
# Verifying the eight-taxon computation by kernel reduction

For 0thomas with OpenAI Codex (gpt-6), December 2026.

The definitions below check untrusted finite data. The generator is in
certify.py. The file Sharp.lean assembles the checked results.
-/

/-! ## MaskBits -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Use natural numbers for parallel predicates. Each set bit addresses one
object. A mask may have no bits, and no global word size is assumed.
-/
abbrev Leaf := Fin 8
abbrev Column := Leaf → Fin 4

def Has (w i : ℕ) : Prop := w.testBit i = true

def minus (w q : ℕ) : ℕ := w ^^^ (w &&& q)

def included (w q : ℕ) : Bool := (w &&& q) == w

def unite {α : Type} (f : α → ℕ) : List α → ℕ
  | [] => 0
  | x :: xs => f x ||| unite f xs

def indexes : ℕ → List ℕ
  | 0 => []
  | n+1 => n :: indexes n

variable {i n u v : ℕ}

@[simp] theorem has_and : Has (u &&& v) i ↔ Has u i ∧ Has v i := by
  simp [Has]

@[simp] theorem has_or : Has (u ||| v) i ↔ Has u i ∨ Has v i := by
  simp [Has]

@[simp] theorem has_zero : ¬ Has 0 i := by simp [Has]

@[simp] theorem has_minus : Has (minus u v) i ↔ Has u i ∧ ¬Has v i := by
  simp only [Has,minus,Nat.testBit_xor,Nat.testBit_and]
  cases u.testBit i <;> cases v.testBit i <;> decide

theorem included_sound (h : included u v = true) (hu : Has u i) : Has v i := by
  have he : u &&& v = u := eq_of_beq h
  exact (has_and.mp (he.symm ▸ hu : Has (u &&& v) i)).2

theorem separate_bits (h : u &&& v = 0) (hu : Has u i) (hv : Has v i) : False :=
  has_zero (h ▸ has_and.mpr ⟨hu,hv⟩ : Has 0 i)

@[simp] theorem has_unite {α : Type} {xs : List α} {f : α → ℕ} :
    Has (unite f xs) i ↔ ∃ x ∈ xs, Has (f x) i := by
  induction xs with
  | nil => simp [unite]
  | cons x xs ih => simp [unite, ih]

@[simp] theorem mem_indexes : i ∈ indexes n ↔ i < n := by
  induction n with
  | zero => simp [indexes]
  | succ n ih =>
    rw [indexes,List.mem_cons,ih]
    omega

def leaves (s : ℕ) : Finset Leaf := univ.filter fun x => s.testBit x.val = true

@[simp] theorem in_leaves {x : Leaf} : x ∈ leaves u ↔ Has u x.val := by
  simp [leaves,Has]

@[simp] theorem leaves_zero : leaves 0 = ∅ := by ext; simp

def top : Finset Leaf := univ.erase 7

theorem leaves_root : leaves 127 = top := by
  ext x
  fin_cases x <;> decide

theorem bounded_of_has (h : u < 2 ^ n) (hu : Has u i) : i < n := by
  by_contra! hn
  have le : 2^n ≤ 2^i := Nat.pow_le_pow_right (by decide) hn
  exact Bool.noConfusion (hu.symm.trans (Nat.testBit_lt_two_pow (h.trans_le le)))

theorem leaves_sub (hu : u < 128) : leaves u ⊆ top := by
  intro x hx
  have lt := bounded_of_has (n := 7) hu (in_leaves.mp hx)
  exact mem_erase.mpr ⟨fun h => by subst x; exact (by decide : ¬(7 : Leaf).val < 7) lt,
    mem_univ _⟩

theorem bits_bounded (h : ∀ i, Has u i → i < n) : u < 2 ^ n := by
  refine Nat.lt_pow_two_of_testBit _ fun i hi => ?_
  cases e : u.testBit i
  · rfl
  · exact (Nat.not_lt.mpr hi (h i e)).elim

theorem leaves_inj (hu : u < 128) (hv : v < 128) (e : leaves u = leaves v) : u = v := by
  apply Nat.eq_of_testBit_eq
  intro x
  by_cases hx : x < 8
  · have eq : Has u x ↔ Has v x := by
      change Has u (⟨x,hx⟩ : Leaf).val ↔ Has v (⟨x,hx⟩ : Leaf).val
      rw [← in_leaves, ← in_leaves, e]
    exact Bool.eq_iff_iff.mpr eq
  · have lu : ¬Has u x := fun h => hx (Nat.lt_succ_of_lt (bounded_of_has (n := 7) hu h))
    have lv : ¬Has v x := fun h => hx (Nat.lt_succ_of_lt (bounded_of_has (n := 7) hv h))
    exact Bool.eq_iff_iff.mpr (iff_of_false lu lv)

theorem index_of_leaves {A : Finset Leaf} (h : A ⊆ top) :
    ∃ a : ℕ, a < 128 ∧ leaves a = A := by
  let a := unite (fun x : Leaf => 2^x.val) A.toList
  have ha (j : ℕ) : Has a j ↔ ∃ x ∈ A, x.val = j := by
    simp only [a,has_unite,Finset.mem_toList]
    simp [Has,Nat.testBit_two_pow]
  refine ⟨a,bits_bounded (n := 7) ?_,?_⟩
  · intro j hj
    obtain ⟨x,hx,rfl⟩ := (ha j).mp hj
    have ne := (mem_erase.mp (h hx)).1
    have neval : x.val ≠ 7 := fun e => ne (Fin.ext e)
    have hx8 : x.val < 8 := x.isLt
    omega
  · ext x
    rw [in_leaves,ha]
    exact ⟨fun ⟨_,hy,e⟩ => Fin.ext e ▸ hy,fun hx => ⟨x,hx,rfl⟩⟩

theorem leaves_minus : leaves (minus u v) = leaves u \ leaves v := by
  ext
  simp

theorem smaller (hu : u < 128) : minus u v < 128 :=
  bits_bounded (n := 7) fun _ h => bounded_of_has hu (has_minus.mp h).1

theorem disjoint_leaves (he : u &&& v = 0) {x : Leaf} (hx : x ∈ leaves u) (hy : x ∈ leaves v) :
    False := separate_bits he (in_leaves.mp hx) (in_leaves.mp hy)

theorem leaves_included (he : included u v = true) : leaves u ⊆ leaves v :=
  fun _ hx => in_leaves.mpr (included_sound he (in_leaves.mp hx))

theorem included_of_leaves (hu : u < 128) (sub : leaves u ⊆ leaves v) :
    included u v = true := by
  apply beq_iff_eq.mpr
  apply Nat.eq_of_testBit_eq
  intro j
  apply Bool.eq_iff_iff.mpr
  change Has (u &&& v) j ↔ Has u j
  rw [has_and]
  refine ⟨And.left,fun h => ⟨h,?_⟩⟩
  let x : Leaf := ⟨j,Nat.lt_succ_of_lt (bounded_of_has (n := 7) hu h)⟩
  exact in_leaves.mp (sub (in_leaves.mpr h : x ∈ leaves u))

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## ForkTable -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A table has one row per cluster and one bit per tree. A second table
provides possible first children, up to swapping the two children.
No assumption is made about the provenance or order of either table.
-/

def proper (s a : ℕ) : Bool := a != 0 && a != s && included a s

structure Forest where
  live : ℕ
  node : ℕ → ℕ
  parts : ℕ → List ℕ

namespace Forest

variable {b a s t y : ℕ} {S : Forest}

def catalog (S : Forest) (s : ℕ) : Bool :=
  ((S.parts s).all fun a => a < 128 && proper s a) &&
    (indexes 128).all fun a =>
      !proper s a || (S.parts s).contains a || (S.parts s).contains (minus s a)

def nests (S : Forest) (s : ℕ) : Bool :=
  (indexes 128).all fun t =>
    (s &&& t) == 0 || included s t || included t s || (S.node s &&& S.node t) == 0

def forks (S : Forest) (s : ℕ) : Bool :=
  (S.parts s).isEmpty ||
    included (S.node s) (unite (fun a => S.node a &&& S.node (minus s a)) (S.parts s))

def check (S : Forest) : Bool :=
  included S.live (S.node 0) && included S.live (S.node 127) &&
    (indexes 128).all fun s => S.catalog s && S.nests s && S.forks s

def tree (S : Forest) (y : ℕ) : Set (Finset Leaf) :=
  {A | ∃ s, s < 128 ∧ Has (S.node s) y ∧ leaves s = A}

theorem mem_tree (hs : s < 128) : leaves s ∈ S.tree y ↔ Has (S.node s) y := by
  constructor
  · rintro ⟨a,ha,hy,eq⟩
    exact leaves_inj ha hs eq ▸ hy
  exact fun h => ⟨s,hs,h,rfl⟩

theorem at_node (hc : S.check = true) (hs : s < 128) :
    S.catalog s = true ∧ S.nests s = true ∧ S.forks s = true := by
  have ht := List.all_eq_true.mp (Bool.and_eq_true_iff.mp hc).2 s (mem_indexes.mpr hs)
  rw [Bool.and_eq_true,Bool.and_eq_true] at ht
  exact ⟨ht.1.1,ht.1.2,ht.2⟩

theorem part_spec (hc : S.check = true) (hs : s < 128) (ha : a ∈ S.parts s) :
    a < 128 ∧ (leaves a).Nonempty ∧ leaves a ⊂ leaves s := by
  have h := List.all_eq_true.mp (Bool.and_eq_true_iff.mp (at_node hc hs).1).1 _ ha
  simp only [proper,Bool.and_eq_true,bne_iff_ne,decide_eq_true_eq] at h
  obtain ⟨bound,⟨nz,diff⟩,incl⟩ := h
  refine ⟨bound,nonempty_iff_ne_empty.mpr ?_,leaves_included incl,?_⟩
  · intro e
    exact nz (leaves_inj bound (by decide : 0 < 128) (e.trans leaves_zero.symm))
  intro inv
  exact diff (leaves_inj bound hs (Subset.antisymm (leaves_included incl) inv))

theorem parts_cover (hc : S.check = true) (hs : s < 128)
    {A : Finset Leaf} (hA : A.Nonempty) (sub : A ⊂ leaves s) :
    ∃ a ∈ S.parts s, leaves a = A ∨ leaves a = leaves s \ A := by
  obtain ⟨a,ha,rfl⟩ := index_of_leaves (sub.1.trans (leaves_sub hs))
  have p := List.all_eq_true.mp (Bool.and_eq_true_iff.mp (at_node hc hs).1).2 a (mem_indexes.mpr ha)
  have nz : a ≠ 0 := by
    rintro rfl
    exact hA.ne_empty leaves_zero
  have ne : a ≠ s := fun e => sub.2 (e ▸ Subset.refl _)
  have good : proper s a = true := by simp [proper,nz,ne,included_of_leaves ha sub.1]
  simp only [good,Bool.not_true,Bool.false_or,Bool.or_eq_true,List.contains_iff_mem] at p
  rcases p with h|h
  · exact ⟨a,h,Or.inl rfl⟩
  exact ⟨_,h,Or.inr leaves_minus⟩

theorem parts_ne (hc : S.check = true) (hs : s < 128) (big : 1 < (leaves s).card) :
    (S.parts s).isEmpty = false := by
  obtain ⟨x,hx,z,hz,ne⟩ := one_lt_card.mp big
  have sub : ({x} : Finset Leaf) ⊂ leaves s :=
    ⟨singleton_subset_iff.mpr hx,fun e => ne (mem_singleton.mp (e hz)).symm⟩
  obtain ⟨a,ha,_⟩ := parts_cover hc hs (singleton_nonempty x) sub
  cases e : S.parts s
  · simp [e] at ha
  · rfl

theorem shape (hc : S.check = true) (hy : Has S.live y) : Shape top (S.tree y) := by
  have base := Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp hc).1
  refine ⟨?_,?_,⟨0,by decide,included_sound base.1 hy,leaves_zero⟩,
    ⟨127,by decide,included_sound base.2 hy,leaves_root⟩,?_⟩
  · rintro _ ⟨s,hs,_,rfl⟩
    exact leaves_sub hs
  · rintro _ ⟨s,hs,sy,rfl⟩ _ ⟨t,ht,ty,rfl⟩ x hx hx'
    have h := List.all_eq_true.mp (at_node hc hs).2.1 t (mem_indexes.mpr ht)
    simp only [Bool.or_eq_true,beq_iff_eq] at h
    rcases h with ((h|h)|h)|h
    · exact (disjoint_leaves h hx hx').elim
    · exact .inl (leaves_included h)
    · exact .inr (leaves_included h)
    · exact (separate_bits h sy ty).elim
  · rintro _ ⟨s,hs,sy,rfl⟩ big
    have h := (at_node hc hs).2.2
    rw [forks,parts_ne hc hs big,Bool.false_or] at h
    obtain ⟨a,ha,hit⟩ := has_unite.mp (included_sound h sy)
    obtain ⟨bound,ne,sub⟩ := part_spec hc hs ha
    obtain ⟨left,right⟩ := has_and.mp hit
    exact ⟨leaves a,(mem_tree bound).mpr left,ne,sub,_,smaller hs,right,leaves_minus⟩

end Forest

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## ForestCover -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Enumerate binary decompositions of the outstanding clusters. Intersect
the possible tree indices with each required cluster. A nonzero mask at
every terminal position suffices for coverage, even with repeated trees.
-/
namespace Forest

def grow (S : Forest) : ℕ → List ℕ → ℕ → Bool
  | 0, todo, m => todo.isEmpty && m != 0
  | _+1, [], m => m != 0
  | d+1, s :: ss, m =>
    let k := m &&& S.node s
    if (S.parts s).isEmpty then S.grow d ss k
    else (S.parts s).all fun a => S.grow d (a :: (minus s a) :: ss) k

variable {S : Forest} {s a y d m : ℕ} {F : Set (Finset Leaf)}

theorem choose_part (hc : S.check = true) (h : Shape top F)
    (hs : s < 128) (mem : leaves s ∈ F) (ne : (S.parts s).isEmpty = false) :
    ∃ a ∈ S.parts s, leaves a ∈ F ∧ leaves (minus s a) ∈ F := by
  obtain ⟨p,hp⟩ : ∃ p, p ∈ S.parts s := by
    cases e : S.parts s
    · simp [e] at ne
    · exact ⟨_,List.mem_cons_self⟩
  have large := part_spec hc hs hp
  have big : 1 < (leaves s).card := lt_of_le_of_lt (card_pos.mpr large.2.1)
    (card_lt_card large.2.2)
  obtain ⟨A,hA,pos,sub,other⟩ := h.fork _ mem big
  obtain ⟨a,ha,eq|eq⟩ := parts_cover hc hs pos sub
  · exact ⟨a,ha,eq.symm ▸ hA,by rw [leaves_minus,eq]; exact other⟩
  exact ⟨a,ha,eq.symm ▸ other,by rw [leaves_minus,eq,Finset.sdiff_sdiff_eq_self sub.1]; exact hA⟩

theorem descended (h : Shape top F)
    {A B U : Finset Leaf} (hA : A ∈ F) (hB : B ∈ F) (sub : A ⊆ U)
    (other : U \ B ∈ F) (ne : A ≠ U) :
    A ⊆ B ∨ A ⊆ U \ B := by
  by_contra! no
  obtain ⟨x,hx,xb⟩ := not_subset.mp no.1
  obtain ⟨z,hz,zc⟩ := not_subset.mp no.2
  have zb : z ∈ B := Classical.byContradiction fun e => zc (mem_sdiff.mpr ⟨sub hz,e⟩)
  have ba := (h.nested _ hA _ hB z hz zb).resolve_left no.1
  have ca := (h.nested _ hA _ other x hx (mem_sdiff.mpr ⟨sub hx,xb⟩)).resolve_left no.2
  apply ne
  refine Subset.antisymm sub ?_
  intro u hu
  by_cases ub : u ∈ B
  · exact ba ub
  exact ca (mem_sdiff.mpr ⟨hu,ub⟩)

theorem grow_sound (hc : S.check = true) (h : Shape top F)
    {todo : List ℕ} (ht : ∀ s ∈ todo, s < 128 ∧ leaves s ∈ F)
    (hg : S.grow d todo m = true) :
    ∃ y, Has m y ∧ ∀ s ∈ todo, ∀ A ∈ F, A.Nonempty → A ⊆ leaves s → A ∈ S.tree y := by
  induction d generalizing todo m with
  | zero =>
    simp [grow] at hg
    obtain ⟨rfl,nz⟩ := hg
    obtain ⟨y,hy⟩ := Nat.exists_testBit_of_ne_zero nz
    exact ⟨y,hy,by simp⟩
  | succ d ih =>
    cases todo with
    | nil =>
      obtain ⟨y,hy⟩ := Nat.exists_testBit_of_ne_zero (show m ≠ 0 by simpa [grow] using hg)
      exact ⟨y,hy,by simp⟩
    | cons s ss =>
      obtain ⟨hs,hF⟩ := ht s List.mem_cons_self
      have tail : ∀ t ∈ ss, t < 128 ∧ leaves t ∈ F := fun _ h => ht _ (List.mem_cons_of_mem _ h)
      rw [grow] at hg
      by_cases last : (S.parts s).isEmpty = true
      · simp only [last,if_true] at hg
        obtain ⟨y,hy,H⟩ := ih tail hg
        obtain ⟨ym,ys⟩ := has_and.mp hy
        refine ⟨y,ym,?_⟩
        intro t ht' A hA hn sub
        rcases List.mem_cons.mp ht' with rfl|ht'
        · have bound : (leaves t).card ≤ 1 := by
            by_contra! big
            exact Bool.noConfusion (last.symm.trans (parts_ne hc hs big))
          obtain ⟨x,hx⟩ := hn
          have eq := Subset.antisymm sub (show leaves t ⊆ A from fun z hz =>
            (card_le_one.mp bound x (sub hx) z hz) ▸ hx)
          rw [eq,mem_tree hs]
          exact ys
        exact H t ht' A hA hn sub
      · rw [if_neg last] at hg
        obtain ⟨a,ha,haF,hbF⟩ := choose_part hc h hs hF (Bool.eq_false_iff.mpr last)
        obtain ⟨ha',_,_⟩ := part_spec hc hs ha
        have nested : ∀ r ∈ a :: minus s a :: ss, r < 128 ∧ leaves r ∈ F := by
          intro r hr
          rcases List.mem_cons.mp hr with rfl|hr
          · exact ⟨ha',haF⟩
          rcases List.mem_cons.mp hr with rfl|hr
          · exact ⟨smaller hs,hbF⟩
          exact tail r hr
        obtain ⟨y,hy,H⟩ := ih nested (List.all_eq_true.mp hg a ha)
        obtain ⟨ym,ys⟩ := has_and.mp hy
        refine ⟨y,ym,?_⟩
        intro t ht' A hA hn sub
        rcases List.mem_cons.mp ht' with eq|ht'
        · subst t
          by_cases eq : A = leaves s
          · rw [eq,mem_tree hs]
            exact ys
          have side := descended h hA haF sub (leaves_minus ▸ hbF) eq
          rcases side with left|right
          · exact H _ List.mem_cons_self A hA hn left
          · exact H (minus s a) (by simp) A hA hn (by rw [leaves_minus]; exact right)
        exact H _ (List.mem_cons_of_mem _ (List.mem_cons_of_mem _ ht')) A hA hn sub

def complete (S : Forest) : Bool := S.grow 13 [127] S.live

theorem represents (hc : S.check = true) (hg : S.complete = true) (h : Shape top F) :
    ∃ y, Has S.live y ∧ S.tree y = F := by
  have todo : ∀ s ∈ [127], s < 128 ∧ leaves s ∈ F := by
    intro s hs
    simp only [List.mem_singleton] at hs
    subst s
    exact ⟨by decide,leaves_root.symm ▸ h.top⟩
  obtain ⟨y,hy,H⟩ := grow_sound hc h todo (d := 13) hg
  have q := shape hc hy
  have sub : F ⊆ S.tree y := by
    intro A hA
    by_cases ne : A = ∅
    · exact ne.symm ▸ q.empty
    exact H _ List.mem_cons_self A hA (nonempty_iff_ne_empty.mpr ne)
      (by rw [leaves_root]; exact h.sub _ hA)
  exact ⟨y,hy,Set.Subset.antisymm (fun A hA =>
    h.maximal.add _ (q.sub _ hA) (fun B hB => q.nested _ hA _ (sub hB))) sub⟩

end Forest

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Album -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A column is described by the relation of having the same state, so the
names of the states do not have to be enumerated. The verification tries
all assignments of a leaf to an existing class, and to a fresh class if
the four-state budget permits one.
-/
def tips : List Leaf := [0,1,2,3,4,5,6,7]

@[simp] theorem mem_tips (x : Leaf) : x ∈ tips := by fin_cases x <;> decide

structure Album where
  live : ℕ
  same : Leaf → Leaf → ℕ

namespace Album

variable {A : Album} {x y z : Leaf} {j m : ℕ} {c : Column} {rs xs : List Leaf}

def eqcheck (A : Album) : Bool :=
  tips.all fun x =>
    included A.live (A.same x x) &&
      tips.all fun y =>
        (A.same x y == A.same y x) &&
          tips.all fun z => included (A.same x y &&& A.same y z) (A.same x z)

def fill (A : Album) : List Leaf → List Leaf → ℕ → Bool
  | [], _, w => w != 0
  | x :: xs, rs, w =>
    (rs.all fun y => A.fill xs rs (w &&& A.same x y)) &&
      (4 ≤ rs.length || A.fill xs (x :: rs) (minus w (unite (A.same x) rs)))

def check (A : Album) : Bool := A.eqcheck && A.fill tips [] A.live

def Match (A : Album) (c : Column) (j : ℕ) (xs : List Leaf) : Prop :=
  ∀ x ∈ xs, ∀ y ∈ xs, Has (A.same x y) j ↔ c x = c y

def Codes (A : Album) (c : Column) (j : ℕ) : Prop :=
  Has A.live j ∧ ∀ x y, Has (A.same x y) j ↔ c x = c y

theorem identical (he : A.eqcheck = true) (h : Has A.live j) (x : Leaf) :
    Has (A.same x x) j :=
  included_sound (Bool.and_eq_true_iff.mp (List.all_eq_true.mp he x (mem_tips _))).1 h

theorem exchange (he : A.eqcheck = true) (x y : Leaf) : A.same x y = A.same y x := by
  have hx := (Bool.and_eq_true_iff.mp (List.all_eq_true.mp he x (mem_tips _))).2
  exact eq_of_beq (Bool.and_eq_true_iff.mp (List.all_eq_true.mp hx y (mem_tips _))).1

theorem chain (he : A.eqcheck = true) (xy : Has (A.same x y) j) (yz : Has (A.same y z) j) :
    Has (A.same x z) j := by
  have hx := (Bool.and_eq_true_iff.mp (List.all_eq_true.mp he x (mem_tips _))).2
  have hy := (Bool.and_eq_true_iff.mp (List.all_eq_true.mp hx y (mem_tips _))).2
  exact included_sound (List.all_eq_true.mp hy z (mem_tips _)) (has_and.mpr ⟨xy,yz⟩)

theorem enlarge (he : A.eqcheck = true) (live : Has A.live j) (h : A.Match c j xs)
    (step : ∀ y ∈ xs, Has (A.same x y) j ↔ c x = c y) : A.Match c j (x :: xs) := by
  intro u hu v hv
  rcases List.mem_cons.mp hu with rfl|tailU
  · rcases List.mem_cons.mp hv with rfl|hv
    · exact iff_of_true (identical he live _) rfl
    exact step _ hv
  rcases List.mem_cons.mp hv with rfl|hv
  · rw [exchange he,eq_comm (a := c u)]
    exact step _ tailU
  exact h u tailU v hv

theorem fill_sound (he : A.eqcheck = true) (test : A.fill xs rs m = true)
    (live : ∀ j, Has m j → Has A.live j)
    (old : ∀ j, Has m j → A.Match c j rs)
    (uniq : (rs.map c).Nodup) :
    ∃ j, Has m j ∧ A.Match c j (xs ++ rs) := by
  induction xs generalizing rs m with
  | nil =>
    obtain ⟨j,hj⟩ := Nat.exists_testBit_of_ne_zero (show m ≠ 0 by simpa [fill] using test)
    exact ⟨j,hj,old j hj⟩
  | cons x xs ih =>
    rw [fill,Bool.and_eq_true] at test
    by_cases prior : ∃ y ∈ rs, c x = c y
    · obtain ⟨y,hy,eq⟩ := prior
      have call := List.all_eq_true.mp test.1 _ hy
      obtain ⟨j,hj,rep⟩ := ih call (fun _ h => live _ (has_and.mp h).1)
        (fun _ h => old _ (has_and.mp h).1) uniq
      obtain ⟨inm,xy⟩ := has_and.mp hj
      refine ⟨j,inm,enlarge he (live _ inm) rep ?_⟩
      intro z hz
      have yz := rep y (List.mem_append_right _ hy) z hz
      rw [eq,← yz]
      exact ⟨fun xz => chain he (by rw [exchange he]; exact xy) xz,chain he xy⟩
    · push Not at prior
      have next : ((x :: rs).map c).Nodup := by
        rw [List.map_cons,List.nodup_cons]
        exact ⟨fun h => by obtain ⟨y,hy,e⟩ := List.mem_map.mp h; exact prior y hy e.symm,uniq⟩
      have len := next.length_le_card
      rw [List.length_map,List.length_cons,Fintype.card_fin] at len
      have call : A.fill xs (x :: rs) (minus m (unite (A.same x) rs)) = true := by
        simpa [show ¬4 ≤ rs.length by omega] using test.2
      have init : ∀ j, Has (minus m (unite (A.same x) rs)) j → A.Match c j (x :: rs) := by
        intro j hj
        obtain ⟨inm,no⟩ := has_minus.mp hj
        exact enlarge he (live _ inm) (old _ inm) (fun y hy =>
          iff_of_false (fun p => no (has_unite.mpr ⟨y,hy,p⟩)) (prior y hy))
      obtain ⟨j,hj,rep⟩ := ih call (fun _ h => live _ (has_minus.mp h).1) init next
      have perm (u) (hu : u ∈ (x :: xs) ++ rs) : u ∈ xs ++ x :: rs := by
        simp only [List.mem_append,List.mem_cons] at *
        tauto
      exact ⟨j,(has_minus.mp hj).1,fun u hu v hv => rep _ (perm u hu) _ (perm v hv)⟩

theorem represents (check : A.check = true) (c : Column) : ∃ j, A.Codes c j := by
  obtain ⟨he,hf⟩ := Bool.and_eq_true_iff.mp check
  obtain ⟨j,hj,h⟩ := fill_sound (c := c) he hf (fun _ h => h) (by simp [Match]) (by simp)
  exact ⟨j,hj,fun x y => h x (by simp) y (by simp)⟩

end Album

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Incidence -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Couple the two finite tables. The auxiliary failure table is transposed
relative to tree masks. At a cut, union the matches between each leaf
and the opposite side. A conflict is exactly two such matches at leaves
with different states.
-/

def goes (A : Album) (s : ℕ) (x : Leaf) : ℕ :=
  unite (fun y : Leaf => if s.testBit x.val == s.testBit y.val then 0 else A.same x y) tips

def collisions (A : Album) (s : ℕ) : ℕ :=
  unite (fun x => unite (fun y => minus (goes A s x &&& goes A s y) (A.same x y)) tips) tips

structure Incidence where
  S : Forest
  A : Album
  fail : ℕ → ℕ

namespace Incidence

def coherent (I : Incidence) : Bool :=
  (indexes 128).all fun s => I.fail s == collisions I.A s

structure Sound (I : Incidence) : Prop where
  valid : I.S.check = true
  total : I.S.complete = true
  columns : I.A.check = true
  sync : I.coherent = true

variable {I : Incidence} {A : Album} {c : Column} {s j y : ℕ} {a : Fin 4} {x : Leaf}

@[simp] theorem cut_leaves (s : ℕ) (x : Leaf) : cut (leaves s) x = s.testBit x.val := by
  simp [cut,in_leaves,Has]

theorem goes_iff (code : A.Codes c j) :
    Has (goes A s x) j ↔ ∃ z, c x = c z ∧ s.testBit x.val ≠ s.testBit z.val := by
  rw [goes,has_unite]
  constructor
  · rintro ⟨z,_,h⟩
    split at h
    · exact (has_zero h).elim
    · rename_i he
      exact ⟨z,(code.2 _ _).mp h,fun eq => he (beq_iff_eq.mpr eq)⟩
  rintro ⟨z,eq,ne⟩
  refine ⟨z,mem_tips _,?_⟩
  rw [if_neg (fun e => ne (eq_of_beq e))]
  exact (code.2 _ _).mpr eq

theorem divides_iff (code : A.Codes c j) :
    Bridge.Divides univ (cut (leaves s)) c a ↔ ∃ x, Has (goes A s x) j ∧ c x = a := by
  simp only [Bridge.Divides,mem_univ,true_and,cut_leaves,goes_iff code]
  constructor
  · rintro ⟨u,v,ua,va,ne⟩
    exact ⟨u,⟨v,ua.trans va.symm,ne⟩,ua⟩
  rintro ⟨u,⟨v,uv,ne⟩,ua⟩
  exact ⟨u,v,ua,uv.symm.trans ua,ne⟩

theorem fails_iff (h : I.Sound) (code : I.A.Codes c j) (hs : s < 128) :
    fails univ (leaves s) c ↔ Has (I.fail s) j := by
  have eq := eq_of_beq (List.all_eq_true.mp h.sync s (mem_indexes.mpr hs))
  rw [eq,collisions]
  simp only [fails,divides_iff code,has_unite,mem_tips,true_and,has_minus,has_and,code.2]
  constructor
  · rintro ⟨a,b,⟨u,hu,rfl⟩,⟨v,hv,rfl⟩,ne⟩
    exact ⟨u,v,⟨hu,hv⟩,ne⟩
  rintro ⟨u,v,⟨hu,hv⟩,ne⟩
  exact ⟨_,_,⟨u,hu,rfl⟩,⟨v,hv,rfl⟩,ne⟩

/-- All indices of trees that accept a given column. -/
def grant (I : Incidence) (j : ℕ) : ℕ :=
  minus I.S.live (unite (fun s => if (I.fail s).testBit j then I.S.node s else 0) (indexes 128))

theorem has_grant : Has (I.grant j) y ↔
    Has I.S.live y ∧ ∀ s, s < 128 → Has (I.S.node s) y → ¬Has (I.fail s) j := by
  simp only [grant,has_minus,has_unite,mem_indexes]
  constructor
  · rintro ⟨hy,no⟩
    refine ⟨hy,fun s hs hit bad => no ⟨s,hs,?_⟩⟩
    unfold Has at bad
    rw [if_pos bad]
    exact hit
  · rintro ⟨hy,h⟩
    refine ⟨hy,?_⟩
    rintro ⟨s,hs,k⟩
    split at k
    · exact h s hs k (by assumption)
    · exact has_zero k

theorem grant_iff (h : I.Sound) (code : I.A.Codes c j) :
    Has (I.grant j) y ↔ Has I.S.live y ∧ accepts univ (I.S.tree y) c := by
  rw [has_grant]
  refine and_congr_right fun _ => ?_
  constructor
  · rintro f _ ⟨s,hs,sy,rfl⟩
    exact fun bad => f _ hs sy ((fails_iff h code hs).mp bad)
  · intro f s hs sy bad
    exact f _ ((Forest.mem_tree hs).mpr sy) ((fails_iff h code hs).mpr bad)

theorem compatible {β : Type} {D : Finset β} {M : β → Column} (h : I.Sound) :
    Compatible univ D M ↔
      ∃ y, Has I.S.live y ∧ ∀ i ∈ D, accepts univ (I.S.tree y) (M i) := by
  rw [compatible_iff_shape (mem_univ (7 : Leaf))]
  constructor
  · rintro ⟨F,hF,H⟩
    obtain ⟨y,hy,rfl⟩ := Forest.represents h.valid h.total hF
    refine ⟨y,hy,?_⟩
    rintro i hi A hA ⟨a,b,ha,hb,ab⟩
    exact ab (H i hi A hA a b ha hb)
  rintro ⟨y,hy,H⟩
  exact ⟨_,Forest.shape h.valid hy,fun i hi A hA a b ha hb =>
    Classical.byContradiction fun ab => H i hi _ hA ⟨a,b,ha,hb,ab⟩⟩

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Capacity -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A full hierarchy on seven leaves has at most fourteen clusters,
including its empty cluster. The check of a proposed list of five
internal edges only needs their presence and distinctness. This avoids
reconsidering every possible cluster at every use of a tree.
-/

theorem capacity {U : Finset Leaf} {F : Set (Finset Leaf)}
    (h : Shape U F) (ne : U.Nonempty) :
    ∃ B : Finset (Finset Leaf), B.card + 1 ≤ 2 * U.card ∧
      ∀ A ∈ F, A.Nonempty → A ∈ B := by
  induction n : U.card using Nat.strong_induction_on generalizing U F with
  | h n ih =>
    by_cases small : U.card ≤ 1
    · refine ⟨{U},by rw [card_singleton]; have := card_pos.mpr ne; omega,?_⟩
      intro A hA hn
      obtain ⟨x,hx⟩ := hn
      refine mem_singleton.mpr (Subset.antisymm (h.sub _ hA) ?_)
      exact fun z hz => (card_le_one.mp small x (h.sub _ hA hx) z hz) ▸ hx
    obtain ⟨B,P,Q,bn,bu,p,q,rfl⟩ := h.split (by omega)
    have lt := card_lt_card bu
    have card := card_sdiff_add_card_eq_card bu.1
    have pos := card_pos.mpr bn
    obtain ⟨D,d,hd⟩ := ih B.card (by omega) p bn rfl
    obtain ⟨E,e,he⟩ := ih (U \ B).card (by omega) q (sdiff_nonempty_of_card_lt_card lt) rfl
    refine ⟨insert U (D ∪ E),?_,?_⟩
    · have := card_insert_le U (D ∪ E)
      have := card_union_le D E
      omega
    · rintro A (rfl|a|a) hn
      · exact mem_insert_self _ _
      · exact mem_insert_of_mem (mem_union_left _ (hd _ a hn))
      exact mem_insert_of_mem (mem_union_right _ (he _ a hn))

namespace Incidence

def trivialCodes : List ℕ := [0,1,2,4,8,16,32,64,127]

def background (I : Incidence) : Bool :=
  trivialCodes.all fun s => included I.S.live (I.S.node s) && I.fail s == 0

def members (I : Incidence) (y : ℕ) : Finset ℕ :=
  (range 128).filter fun s => (I.S.node s).testBit y = true

variable {I : Incidence} {y s : ℕ}

theorem mem_members : s ∈ I.members y ↔ s < 128 ∧ Has (I.S.node s) y := by
  simp [members,Has]

theorem members_card (h : I.Sound) (hy : Has I.S.live y) : (I.members y).card ≤ 14 := by
  have shape := Forest.shape h.valid hy
  obtain ⟨B,b,mem⟩ := capacity shape (show top.Nonempty by exact ⟨0,by decide⟩)
  have size : top.card = 7 := by decide
  have sub : (I.members y).image leaves ⊆ insert ∅ B := by
    intro A hA
    obtain ⟨s,hs,rfl⟩ := mem_image.mp hA
    obtain ⟨lt,hit⟩ := mem_members.mp hs
    by_cases emp : leaves s = ∅
    · exact mem_insert.mpr (.inl emp)
    exact mem_insert_of_mem (mem _ ((Forest.mem_tree lt).mpr hit) (nonempty_iff_ne_empty.mpr emp))
  have inj : Set.InjOn leaves (I.members y) := fun _ ha _ hb e =>
    leaves_inj (mem_members.mp ha).1 (mem_members.mp hb).1 e
  have count := card_le_card sub
  rw [card_image_of_injOn inj] at count
  have := card_insert_le (∅ : Finset Leaf) B
  omega

def wt (I : Incidence) (xs : List ℕ) : ℕ :=
  xs.foldr (fun s t => I.S.node s &&& t) I.S.live

def tag (I : Incidence) (xs : List ℕ) : Bool :=
  (I.wt xs != 0) && xs.length == 5 && decide xs.Nodup &&
    xs.all fun s => s < 128 && I.fail s != 0

def misses (I : Incidence) (xs : List ℕ) : ℕ := unite I.fail xs

theorem has_wt {xs : List ℕ} : Has (I.wt xs) y ↔
    Has I.S.live y ∧ ∀ s ∈ xs, Has (I.S.node s) y := by
  induction xs with
  | nil => simp [wt]
  | cons a xs ih =>
    change Has (I.S.node a &&& I.wt xs) y ↔ _
    rw [has_and,ih]
    simp only [List.mem_cons]
    grind

theorem tag_range {xs : List ℕ} (ht : I.tag xs = true) :
    ∀ s ∈ xs, s < 128 ∧ I.fail s ≠ 0 := by
  have z := (Bool.and_eq_true_iff.mp ht).2
  simpa only [List.all_eq_true,Bool.and_eq_true,decide_eq_true_eq,bne_iff_ne] using z

theorem tag_covers (h : I.Sound) (bg : I.background = true)
    {xs : List ℕ} (ht : I.tag xs = true) :
    ∃ y, Has I.S.live y ∧ ∀ s < 128, Has (I.S.node s) y → s ∈ xs ∨ I.fail s = 0 := by
  have sub := tag_range ht
  simp only [tag,Bool.and_eq_true,beq_iff_eq,bne_iff_ne,decide_eq_true_eq] at ht
  obtain ⟨⟨⟨nz,size⟩,nd⟩,_⟩ := ht
  obtain ⟨y,hy⟩ := Nat.exists_testBit_of_ne_zero nz
  obtain ⟨live,all⟩ := has_wt.mp hy
  have basic (s) (hs : s ∈ trivialCodes) : s ∈ I.members y ∧ I.fail s = 0 := by
    obtain ⟨i,e⟩ := Bool.and_eq_true_iff.mp (List.all_eq_true.mp bg s hs)
    have b : trivialCodes.all (fun s => decide (s < 128)) = true := by decide
    exact ⟨mem_members.mpr ⟨of_decide_eq_true (List.all_eq_true.mp b _ hs),included_sound i live⟩,
      eq_of_beq e⟩
  have left : xs.toFinset ⊆ I.members y := by
    intro s hs
    have hs' := List.mem_toFinset.mp hs
    exact mem_members.mpr ⟨(sub s hs').1,all s hs'⟩
  have right : trivialCodes.toFinset ⊆ I.members y :=
    fun s hs => (basic s (List.mem_toFinset.mp hs)).1
  have dis : Disjoint xs.toFinset trivialCodes.toFinset := by
    apply disjoint_left.mpr
    intro s a b
    exact (sub s (List.mem_toFinset.mp a)).2 (basic s (List.mem_toFinset.mp b)).2
  have eq := eq_of_subset_of_card_le (union_subset left right) (by
    rw [card_union_of_disjoint dis,List.toFinset_card_of_nodup nd,size]
    exact members_card h live)
  refine ⟨y,live,fun s lt sy => ?_⟩
  have u := mem_members.mpr ⟨lt,sy⟩
  rw [← eq,mem_union,List.mem_toFinset,List.mem_toFinset] at u
  exact u.imp_right (fun k => (basic _ k).2)

theorem tag_works (h : I.Sound) (bg : I.background = true)
    {xs : List ℕ} (ht : I.tag xs = true) :
    ∃ y, Has I.S.live y ∧ ∀ i, ¬Has (I.misses xs) i → Has (I.grant i) y := by
  obtain ⟨y,live,full⟩ := tag_covers h bg ht
  refine ⟨y,live,fun i good => has_grant.mpr ⟨live,?_⟩⟩
  intro s lt sy bad
  rcases full s lt sy with mem|eq
  · exact good (has_unite.mpr ⟨s,mem,bad⟩)
  exact has_zero (eq ▸ bad)

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Domination -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Fix a tree displaying all companions of a pivot. A proposed list of
trees displaying the pivot suffices if every tree displaying the pivot
can be replaced by one on the list without losing a displayed companion.

For each split s the table D s marks trees that display no eligible
companion in conflict with s. Intersecting just five such masks checks
the replacement relation for a single proposed tree.
-/
namespace Incidence

abbrev Panel := List ℕ
abbrev Rows := List Panel
abbrev Dom := ℕ → ℕ

def pool (I : Incidence) (r : Panel) : ℕ := minus I.A.live (I.misses r)

def lost (I : Incidence) (D : Dom) (j : ℕ) : ℕ :=
  unite (fun s => if (I.fail s).testBit j then D s else 0) (indexes 128)

def dual (I : Incidence) (r : Panel) (D : Dom) (js : List ℕ) : Bool :=
  included (I.pool r) (unite (fun j => 2^j) js) &&
    js.all fun j => (I.grant j &&& I.lost D j) == 0

def Dominates (I : Incidence) (r : Panel) (D : Dom) : Prop :=
  ∀ j, Has (I.pool r) j → ∀ y, Has (I.grant j) y →
    ∀ s < 128, Has (D s) y → ¬Has (I.fail s) j

def replaces (I : Incidence) (D : Dom) (xs : Panel) : ℕ :=
  xs.foldr (fun s m => D s &&& m) I.S.live

def rows (I : Incidence) (D : Dom) (p : ℕ) (L : Rows) : Bool :=
  included (I.grant p) (unite (I.replaces D) L) &&
    L.all fun t => I.tag t && !(I.misses t).testBit p

variable {I : Incidence} {r t : Panel} {D : Dom} {y p j : ℕ} {L : Rows}

theorem dual_ok {js : List ℕ} (h : I.dual r D js = true) : I.Dominates r D := by
  obtain ⟨inc,ok⟩ := Bool.and_eq_true_iff.mp h
  intro j hj y hy s hs sy bad
  obtain ⟨a,ha,eq⟩ := has_unite.mp (included_sound inc hj)
  have e : a = j := by simpa [Has,Nat.testBit_two_pow] using eq
  subst a
  have dis := eq_of_beq (List.all_eq_true.mp ok j ha)
  apply separate_bits dis hy
  refine has_unite.mpr ⟨s,mem_indexes.mpr hs,?_⟩
  unfold Has at bad
  rw [if_pos bad]
  exact sy

theorem has_replaces : Has (I.replaces D t) y ↔
    Has I.S.live y ∧ ∀ s ∈ t, Has (D s) y := by
  induction t with
  | nil => simp [replaces]
  | cons a xs ih =>
    change Has (D a &&& I.replaces D xs) y ↔ _
    rw [has_and,ih]
    simp only [List.mem_cons]
    grind

theorem replacement (hd : I.Dominates r D) (hr : I.rows D p L = true)
    (hy : Has (I.grant p) y) :
    ∃ t ∈ L, ∀ j, Has (I.pool r) j → Has (I.grant j) y → ¬Has (I.misses t) j := by
  obtain ⟨inc,ok⟩ := Bool.and_eq_true_iff.mp hr
  obtain ⟨t,ht,rep⟩ := has_unite.mp (included_sound inc hy)
  have valid := (Bool.and_eq_true_iff.mp (List.all_eq_true.mp ok _ ht)).1
  refine ⟨t,ht,?_⟩
  intro j hj h bad
  obtain ⟨s,hs,conflict⟩ := has_unite.mp bad
  exact hd j hj y h s (tag_range valid _ hs).1 ((has_replaces.mp rep).2 _ hs) conflict

theorem displayed (h : I.Sound) (bg : I.background = true)
    (hr : I.rows D p L = true) (ht : t ∈ L) :
    ∃ y, Has (I.grant p) y ∧ ∀ j, ¬Has (I.misses t) j → Has (I.grant j) y := by
  obtain ⟨valid,good⟩ :=
    Bool.and_eq_true_iff.mp (List.all_eq_true.mp (Bool.and_eq_true_iff.mp hr).2 t ht)
  obtain ⟨y,_,all⟩ := tag_works h bg valid
  refine ⟨y,all p ?_,all⟩
  intro bad
  unfold Has at bad
  simp [bad] at good

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## PrivateBits -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Deleting the lowest set bit decreases the cardinality of any collection
of represented indices by at most one. The stopping rule uses this fact
to bound the number of remaining private witnesses.
-/
namespace Search

theorem lost_low {u j : ℕ} (h : Has u 0) (hj : Has u j) (no : ¬ Has (u-1) j) : j = 0 := by
  cases j with
  | zero => rfl
  | succ j =>
    have odd : u % 2 = 1 := Nat.mod_two_eq_one_iff_testBit_zero.mpr h
    have e : (u-1)/2 = u/2 := by omega
    unfold Has at hj no
    rw [Nat.testBit_succ] at hj no
    exact (no (e.symm ▸ hj)).elim

theorem one_lost {u i j : ℕ} (hi : Has u i) (ni : ¬ Has (u-1) i)
    (hj : Has u j) (nj : ¬ Has (u-1) j) : i = j := by
  induction i generalizing j u with
  | zero => exact (lost_low hi hj nj).symm
  | succ i ih =>
    cases j with
    | zero => exact lost_low hj hi ni
    | succ j =>
      unfold Has at hi ni hj nj
      rw [Nat.testBit_succ] at hi ni hj nj
      by_cases e : (u-1)/2 = u/2
      · exact (ni (e.symm ▸ hi)).elim
      have eq : (u-1)/2 = u/2-1 := by omega
      rw [eq] at ni nj
      exact congrArg Nat.succ (ih hi ni hj nj)

def short : ℕ → ℕ → Bool
  | 0, _ => false
  | k+1, u => u == 0 || short k (u &&& (u-1))

theorem short_sound {k u : ℕ} (h : short k u = true)
    {S : Finset ℕ} (hs : ∀ i ∈ S, Has u i) : S.card < k := by
  induction k generalizing u S with
  | zero => simp [short] at h
  | succ k ih =>
    rw [short,Bool.or_eq_true] at h
    rcases h with z|more
    · have eq := eq_of_beq z
      have emp := eq_empty_of_forall_notMem (s := S) (fun i hi => has_zero (eq ▸ hs i hi))
      simp [emp]
    let T := S.filter fun i => (u-1).testBit i = true
    have bound : T.card < k :=
      ih more fun i hi => has_and.mpr ⟨hs i (mem_filter.mp hi).1,(mem_filter.mp hi).2⟩
    have once : (S \ T).card ≤ 1 := by
      apply card_le_one.mpr
      intro i hi j hj
      obtain ⟨a,b⟩ := mem_sdiff.mp hi
      obtain ⟨c,d⟩ := mem_sdiff.mp hj
      exact one_lost (hs _ a) (fun z => b (mem_filter.mpr ⟨a,z⟩)) (hs _ c)
        (fun z => d (mem_filter.mpr ⟨c,z⟩))
    have cover := card_sdiff_add_card_eq_card (show T ⊆ S from filter_subset _ _)
    omega

end Search

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## SearchState -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A search state consists of the still eligible columns, the uncovered
rows, how many more columns are required, and one mask of potential
private witnesses for each previous choice. Rows are indexed from zero.
-/
namespace Search

abbrev Matrix := List ℕ

def line : Matrix → ℕ → ℕ
  | [], _ => 0
  | m :: _, 0 => m
  | _ :: ms, i+1 => line ms i

def zone : Matrix → ℕ → ℕ → ℕ
  | [], _, w => w
  | m :: ms, q, w =>
    zone ms (q >>> 1) (if q.testBit 0 then w &&& m else minus w m)

variable {a i n w q k u j : ℕ} {R : Matrix}

theorem line_at {r : ℕ} (hm : r ∈ R) : ∃ i < R.length, line R i = r := by
  induction R with
  | nil => simp at hm
  | cons s ss ih =>
    rcases List.mem_cons.mp hm with rfl|e
    · exact ⟨0,by simp,rfl⟩
    obtain ⟨i,hi,eq⟩ := ih e
    exact ⟨i+1,by simpa using hi,eq⟩

theorem line_mem (hi : i < R.length) : line R i ∈ R := by
  induction R generalizing i with
  | nil => simp at hi
  | cons m ms ih =>
    cases i with
    | zero => exact List.mem_cons_self
    | succ i => exact List.mem_cons_of_mem _ (ih (by simpa using hi))

theorem zone_spec (hz : Has (zone R q w) j) :
    Has w j ∧ ∀ i < R.length, Has (line R i) j ↔ Has q i := by
  induction R generalizing q w with
  | nil => exact ⟨hz,by simp⟩
  | cons m ms ih =>
    rw [zone] at hz
    obtain ⟨left,right⟩ := ih hz
    have head : Has w j ∧ (Has m j ↔ Has q 0) := by
      split at left
      · rename_i h
        have both := has_and.mp left
        exact ⟨both.1,iff_of_true both.2 h⟩
      · rename_i h
        have both := has_minus.mp left
        exact ⟨both.1,iff_of_false both.2 h⟩
    refine ⟨head.1,?_⟩
    intro i hi
    cases i with
    | zero => exact head.2
    | succ i =>
      have step := right i (by simpa using hi)
      simpa only [line,Has,Nat.testBit_shiftRight,Nat.add_comm 1] using step

variable {β : Type} {z : β → ℕ} {B : Finset β} {W : List ℕ}

structure Risk (R : Matrix) (z : β → ℕ) (B : Finset β)
    (a u k : ℕ) (W : List ℕ) : Prop where
  size : k ≤ B.card
  available : ∀ b ∈ B, Has a (z b)
  hits : ∀ i < R.length, Has u i → ∃ b ∈ B, Has (line R i) (z b)
  privateRow : ∀ b ∈ B, ∃ i < R.length, Has u i ∧ Has (line R i) (z b) ∧
    ∀ c ∈ B, c ≠ b → ¬Has (line R i) (z c)
  owed : ∀ w ∈ W, ∃ i < R.length, Has w i ∧ ∀ c ∈ B, ¬Has (line R i) (z c)

namespace Risk

variable (h : Risk R z B a u k W)

include h

theorem not_short : short k u = true → False := by
  classical
  intro small
  have pick : ∀ b, ∃ i, b ∈ B → i < R.length ∧ Has u i ∧ Has (line R i) (z b) ∧
      ∀ c ∈ B, c ≠ b → ¬Has (line R i) (z c) := by
    intro b
    by_cases hb : b ∈ B
    · obtain ⟨i,hi,prop⟩ := h.privateRow b hb
      exact ⟨i,fun _ => ⟨hi,prop⟩⟩
    exact ⟨0,fun e => (hb e).elim⟩
  choose f hf using pick
  have inj : Set.InjOn f B := by
    intro b hb c hc eq
    by_contra ne
    have hit := (hf c hc).2.2.1
    rw [← eq] at hit
    exact (hf b hb).2.2.2 _ hc (Ne.symm ne) hit
  have low := h.size
  have lt : (B.image f).card < k := by
    apply short_sound small
    intro i hi
    obtain ⟨b,hb,rfl⟩ := mem_image.mp hi
    exact (hf _ hb).2.1
  rw [card_image_of_injOn inj] at lt
  omega

theorem unpaid : 0 ∈ W → False := by
  intro mem
  obtain ⟨_,_,absurd,_⟩ := h.owed _ mem
  exact has_zero absurd

theorem impossible (hi : i < R.length) (hu : Has u i)
    (empty : a &&& line R i = 0) : False := by
  obtain ⟨b,hb,hit⟩ := h.hits i hi hu
  exact separate_bits empty (h.available b hb) hit

theorem skip (out : ∀ b ∈ B, ¬Has w (z b)) :
    Risk R z B (minus a w) u k W :=
  ⟨h.size,fun b hb => has_minus.mpr ⟨h.available b hb,out b hb⟩,h.hits,h.privateRow,h.owed⟩

theorem take [DecidableEq β] {w : ℕ} {b : β} (hb : b ∈ B) (pick : Has (zone R q w) (z b)) :
    Risk R z (B.erase b) a (minus u q) (k-1)
      ((u &&& q) :: W.map (fun v => minus v q)) := by
  have matchQ := (zone_spec pick).2
  refine ⟨?_,fun c hc => h.available c (mem_erase.mp hc).2,?_,?_,?_⟩
  · have := h.size
    rw [card_erase_of_mem hb]
    omega
  · intro i hi hu
    obtain ⟨open',no⟩ := has_minus.mp hu
    obtain ⟨c,hc,hit⟩ := h.hits i hi open'
    exact ⟨c,mem_erase.mpr ⟨fun e => no ((matchQ _ hi).mp (e ▸ hit)),hc⟩,hit⟩
  · intro c hc
    obtain ⟨ne,inB⟩ := mem_erase.mp hc
    obtain ⟨i,hi,live,hit,no⟩ := h.privateRow c inB
    exact ⟨i,hi,has_minus.mpr ⟨live,fun e => no _ hb ne.symm ((matchQ _ hi).mpr e)⟩,hit,
      fun d hd => no d (mem_erase.mp hd).2⟩
  · intro v hv
    rcases List.mem_cons.mp hv with rfl|hv
    · obtain ⟨i,hi,live,hit,no⟩ := h.privateRow b hb
      exact ⟨i,hi,has_and.mpr ⟨live,(matchQ _ hi).mp hit⟩,fun d hd =>
        no d (mem_erase.mp hd).2 (mem_erase.mp hd).1⟩
    obtain ⟨w,hw,rfl⟩ := List.mem_map.mp hv
    obtain ⟨i,hi,live,no⟩ := h.owed w hw
    exact ⟨i,hi,has_minus.mpr ⟨live,fun e => no _ hb ((matchQ _ hi).mpr e)⟩,
      fun d hd => no d (mem_erase.mp hd).2⟩

end Risk
end Search

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## SearchRun -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A trace is an untrusted natural number encoding a binary decision tree.
Zero requests a cardinality or private-witness check. An odd word gives
the index of an uncovered row with no available hit. A nonzero even
word supplies a proposed pattern of row hits, a 24-bit length and two
subtraces. Both choices are checked. Truncation or arbitrary input can
only make the checker reject or verify a different, still valid proof.
-/
namespace Search

def decode (n trace : ℕ) : ℕ := (trace >>> 1) &&& (2^n-1)
def width (n trace : ℕ) : ℕ := (trace >>> (1+n)) &&& 16777215
def yes (n trace : ℕ) : ℕ := (trace >>> (25+n)) &&& (2^(width n trace)-1)
def no (n trace : ℕ) : ℕ := trace >>> (25+n+width n trace)

/-- Normalizing the signature before the mask computation lets repeated
uses of one pattern share work. Any fixed mask is sound here. -/
def bucket (R : Matrix) : ℕ → ℕ
  | 0 => zone R 0 (2^2795-1)
  | n+1 => zone R (n+1) (2^2795-1)

theorem bucket_eq (R : Matrix) (q : ℕ) : bucket R q = zone R q (2^2795-1) := by
  cases q <;> rfl

def verify (R : Matrix) : ℕ → ℕ → ℕ → ℕ → List ℕ → ℕ → Bool
  | 0, _, _, _, _, _ => false
  | d+1, a, u, k, W, t =>
    if t == 0 then short k u || W.contains 0
    else if t.testBit 0 then
      let i := t >>> 1
      i < R.length && u.testBit i && ((a &&& line R i) == 0)
    else
      let q := decode R.length t
      verify R d a (minus u q) (k-1) ((u &&& q) :: W.map (fun v => minus v q)) (yes R.length t) &&
      verify R d (minus a (bucket R q)) u k W (no R.length t)

theorem verify_sound {R : Matrix} {a u k t d : ℕ} {W : List ℕ} {β : Type}
    {B : Finset β} {z : β → ℕ}
    (checked : verify R d a u k W t = true) (h : Risk R z B a u k W) : False := by
  classical
  induction d generalizing a u k W t B with
  | zero => simp [verify] at checked
  | succ d ih =>
    rw [verify] at checked
    split at checked
    · rcases Bool.or_eq_true_iff.mp checked with sh|empty
      · exact h.not_short sh
      · exact h.unpaid (List.contains_iff_mem.mp empty)
    split at checked
    · simp only [Bool.and_eq_true,beq_iff_eq,decide_eq_true_eq] at checked
      exact h.impossible checked.1.1 checked.1.2 checked.2
    · obtain ⟨sel,skipCase⟩ := Bool.and_eq_true_iff.mp checked
      by_cases exists_pick : ∃ b ∈ B, Has (bucket R (decode R.length t)) (z b)
      · obtain ⟨b,hb,hp⟩ := exists_pick
        rw [bucket_eq] at hp
        exact ih sel (h.take hb hp)
      · push Not at exists_pick
        exact ih skipCase (h.skip exists_pick)

def start (R : Matrix) (a k t : ℕ) : Bool :=
  verify R 256 a (2^R.length-1) k [] t

theorem start_sound {R : Matrix} {a k t : ℕ} {β : Type} {B : Finset β} {z : β → ℕ}
    (checked : start R a k t = true)
    (available : ∀ b ∈ B, Has a (z b))
    (hits : ∀ r ∈ R, ∃ b ∈ B, Has r (z b))
    (priv : ∀ b ∈ B, ∃ r ∈ R, ∀ c ∈ B, c ≠ b → ¬Has r (z c)) :
    B.card < k := by
  by_contra! high
  refine verify_sound (d := 256) checked (z := z) (B := B) ⟨high,available,?_,?_,by simp⟩
  · exact fun _ hi _ => hits _ (line_mem hi)
  · intro b hb
    obtain ⟨r,hr,no⟩ := priv b hb
    obtain ⟨i,hi,eq⟩ := line_at hr
    obtain ⟨c,hc,hit⟩ := hits r hr
    have e : c = b := Classical.byContradiction fun ne => no c hc ne hit
    subst c
    exact ⟨i,hi,by simp [Has,hi],eq.symm ▸ hit,eq.symm ▸ no⟩

end Search

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## CaseBound -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Translate a minimal obstruction with a chosen pivot into the conditions
on a hitting set. Each companion has a private hit since its deletion
has a display. The checked replacement property preserves that display
on all retained columns.
-/
namespace Incidence

def Fits (r : Panel) (c : Column) : Prop := ∀ s ∈ r, ¬fails univ (leaves s) c

variable {I : Incidence} {r : Panel} {D : Dom} {p k t j : ℕ} {L : Rows}
  {c : Column} {β : Type} [DecidableEq β] {B : Finset β} {M : β → Column} {b : β}

theorem pool_iff (h : I.Sound) (hr : I.tag r = true) (code : I.A.Codes c j) :
    Has (I.pool r) j ↔ Fits r c := by
  rw [pool,has_minus]
  constructor
  · intro hm s hs bad
    exact hm.2 (has_unite.mpr ⟨s,hs,(fails_iff h code (tag_range hr _ hs).1).mp bad⟩)
  intro ok
  refine ⟨code.1,?_⟩
  intro hit
  obtain ⟨s,hs,bad⟩ := has_unite.mp hit
  exact ok s hs ((fails_iff h code (tag_range hr _ hs).1).mpr bad)

theorem misses_iff (h : I.Sound) (hr : I.tag r = true) (code : I.A.Codes c j) :
    ¬Has (I.misses r) j ↔ Fits r c := by
  rw [← pool_iff h hr code,pool,has_minus]
  exact ⟨fun h => ⟨code.1,h⟩,And.right⟩

theorem bound (h : I.Sound) (bg : I.background = true)
    (hr : I.tag r = true) (hd : I.Dominates r D)
    (sub : I.rows D p L = true) (search : Search.start (L.map I.misses) (I.pool r) k t = true)
    (obs : Cover.Obstruction univ B M) (hb : b ∈ B) (code : I.A.Codes (M b) p)
    (fits : ∀ a ∈ B.erase b, Fits r (M a)) : B.card ≤ k := by
  classical
  choose z hz using fun a : β => Album.represents h.columns (M a)
  have grant (a : β) (y : ℕ) := grant_iff (y := y) h (hz a)
  have avail (a : β) (ha : a ∈ B.erase b) : Has (I.pool r) (z a) :=
    (pool_iff h hr (hz a)).mpr (fits a ha)
  have hits (m) (hm : m ∈ L.map I.misses) : ∃ a ∈ B.erase b, Has m (z a) := by
    obtain ⟨s,hs,rfl⟩ := List.mem_map.mp hm
    obtain ⟨y,yp,works⟩ := displayed h bg sub hs
    obtain ⟨live,pivot⟩ := (grant_iff h code).mp yp
    by_contra! no
    apply obs.1
    refine (compatible h).mpr ⟨y,live,?_⟩
    intro a ha
    by_cases e : a = b
    · exact e.symm ▸ pivot
    exact ((grant a y).mp (works _ (no a (mem_erase.mpr ⟨e,ha⟩)))).2
  have priv (a : β) (ha : a ∈ B.erase b) :
      ∃ m ∈ L.map I.misses, ∀ c ∈ B.erase b, c ≠ a → ¬Has m (z c) := by
    obtain ⟨ne,inB⟩ := mem_erase.mp ha
    obtain ⟨y,live,acc⟩ := (compatible h).mp (obs.2 a inB)
    have yp := (grant_iff h code).mpr ⟨live,acc _ (mem_erase.mpr ⟨ne.symm,hb⟩)⟩
    obtain ⟨s,hs,pres⟩ := replacement hd sub yp
    refine ⟨_,List.mem_map.mpr ⟨s,hs,rfl⟩,?_⟩
    intro c hc ca
    exact pres _ (avail c hc)
      ((grant c y).mpr ⟨live,acc _ (mem_erase.mpr ⟨ca,(mem_erase.mp hc).2⟩)⟩)
  have le := Search.start_sound search avail hits priv
  have := card_erase_add_one hb
  omega

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Batch -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A trial is a single pivot, a list of replacement trees and a search
trace. The optional four leaves witness that a pivot uses all four
states. Without that witness the stricter bound of four columns applies.
-/

namespace Incidence

structure Quad where
  x : Leaf
  y : Leaf
  z : Leaf
  w : Leaf

def diverse (A : Album) (p : ℕ) (u : Quad) : Bool :=
  let eq := fun x y => (A.same x y).testBit p
  !(eq u.x u.y || eq u.x u.z || eq u.x u.w ||
    eq u.y u.z || eq u.y u.w || eq u.z u.w)

theorem diverse_sound {A : Album} {c : Column} {p : ℕ} {u : Quad}
    (code : A.Codes c p) (ok : diverse A p u = true) : (univ.image c).card = 4 := by
  obtain ⟨x,y,z,w⟩ := u
  have good : ¬ (Has (A.same x y) p ∨ Has (A.same x z) p ∨ Has (A.same x w) p ∨
      Has (A.same y z) p ∨ Has (A.same y w) p ∨ Has (A.same z w) p) := by
    simp only [diverse,Bool.not_eq_true',Bool.or_eq_false_iff] at ok
    simp [Has,ok.1.1.1.1.1,ok.1.1.1.1.2,ok.1.1.1.2,ok.1.1.2,ok.1.2,ok.2]
  simp only [code.2,not_or] at good
  obtain ⟨xy,xz,xw,yz,yw,zw⟩ := good
  have sub : ({c x,c y,c z,c w} : Finset (Fin 4)) ⊆ univ.image c :=
    insert_subset (mem_image_of_mem _ (mem_univ _))
      (insert_subset (mem_image_of_mem _ (mem_univ _))
      (insert_subset (mem_image_of_mem _ (mem_univ _))
        (singleton_subset_iff.mpr (mem_image_of_mem _ (mem_univ _)))))
  have lo := card_le_card sub
  simp [xy,xz,xw,yz,yw,zw] at lo
  exact Nat.le_antisymm (by simpa using (univ.image c).card_le_univ) lo

structure Trial where
  pivot : ℕ
  four : Option Quad
  keep : Rows
  word : ℕ

def limit (t : Trial) : ℕ := if t.four.isSome then 5 else 4

def trial (I : Incidence) (r : Panel) (D : Dom) (t : Trial) : Bool :=
  t.four.all (diverse I.A t.pivot) &&
    I.rows D t.pivot t.keep &&
      Search.start (t.keep.map I.misses) (I.pool r) (limit t) t.word

def batch (I : Incidence) (r : Panel) (D : Dom) (jobs : List Trial) (mask : ℕ) : Bool :=
  included mask (unite (fun t => 2^t.pivot) jobs) && jobs.all (I.trial r D)

def Outcome {β : Type} (B : Finset β) (M : β → Column) (b : β) : Prop :=
  B.card ≤ 5 ∧ (B.card = 5 → (univ.image (M b)).card = 4)

def Clears (I : Incidence) (r : Panel) (mask : ℕ) : Prop :=
  ∀ (β : Type) [DecidableEq β] (B : Finset β) (M : β → Column) (b : β) (p : ℕ),
    Has mask p → I.A.Codes (M b) p → Cover.Obstruction univ B M → b ∈ B →
      (∀ a ∈ B.erase b, Fits r (M a)) → Outcome B M b

variable {I : Incidence} {r : Panel} {D : Dom} {mask m n : ℕ} {jobs : List Trial}

theorem batch_ok (h : I.Sound) (bg : I.background = true)
    (hr : I.tag r = true) (hd : I.Dominates r D)
    (ok : I.batch r D jobs mask = true) : I.Clears r mask := by
  intro β inst B M b p hp code obs hb fits
  obtain ⟨sub,all⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨t,ht,eq⟩ := has_unite.mp (included_sound sub hp)
  have e : t.pivot = p := by simpa [Has,Nat.testBit_two_pow] using eq
  subst p
  have done := List.all_eq_true.mp all _ ht
  simp only [trial,Bool.and_eq_true] at done
  obtain ⟨⟨rich,rowsOK⟩,trace⟩ := done
  have upper := bound h bg hr hd rowsOK trace obs hb code fits
  unfold limit at upper
  cases q : t.four with
  | none =>
    simp [q] at upper
    exact ⟨by omega,fun he => by omega⟩
  | some u =>
    simp [q] at upper
    rw [q] at rich
    exact ⟨upper,fun _ => diverse_sound code (u := u) rich⟩

theorem Clears.join (left : I.Clears r m) (right : I.Clears r n) : I.Clears r (m ||| n) := by
  intro β inst B M b p hp
  rcases has_or.mp hp with x|x
  · exact left β B M b p x
  exact right β B M b p x

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Flow -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Simultaneously certify a family of leaf permutations. Bit j of field
arrow x y says that permutation j sends leaf x to leaf y. A split can
be used in either orientation.
-/

structure Flow where
  live : ℕ
  arrow : Leaf → Leaf → ℕ

namespace Flow

def check (F : Flow) : Bool :=
  tips.all fun x =>
    included F.live (unite (F.arrow x) tips) &&
    tips.all fun y => (x == y) || tips.all fun z => (F.arrow x z &&& F.arrow y z) == 0

def Runs (F : Flow) (j : ℕ) (e : Leaf ≃ Leaf) : Prop :=
  Has F.live j ∧ ∀ x y, Has (F.arrow x y) j ↔ e x = y

variable {F : Flow} {s t j : ℕ} {e : Leaf ≃ Leaf}

theorem runs (hc : F.check = true) (hj : Has F.live j) : ∃ e, F.Runs j e := by
  have info (x) := Bool.and_eq_true_iff.mp (List.all_eq_true.mp hc x (mem_tips _))
  have pick (x : Leaf) : ∃ y, Has (F.arrow x y) j := by
    obtain ⟨y,_,hit⟩ := has_unite.mp (included_sound (info x).1 hj)
    exact ⟨y,hit⟩
  have unique (x y z : Leaf) (p : Has (F.arrow x z) j) (q : Has (F.arrow y z) j) : x = y := by
    have test := List.all_eq_true.mp (info x).2 y (mem_tips _)
    rcases Bool.or_eq_true_iff.mp test with h|h
    · exact eq_of_beq h
    · exact (separate_bits (eq_of_beq (List.all_eq_true.mp h z (mem_tips _))) p q).elim
  choose f hf using pick
  have inj : Function.Injective f := by
    intro x y eq
    exact unique x y (f x) (hf x) (eq.symm ▸ hf y)
  let e := Equiv.ofBijective f ((Fintype.bijective_iff_injective_and_card f).mpr ⟨inj,rfl⟩)
  have he (x) : Has (F.arrow x (e x)) j := hf x
  refine ⟨e,hj,fun x y => ⟨?_,?_⟩⟩
  · intro xy
    obtain ⟨v,rfl⟩ := e.surjective y
    exact congrArg e (unique x v _ xy (he v))
  exact fun eq => eq ▸ he x

def pull (F : Flow) (t : ℕ) (x : Leaf) : ℕ :=
  unite (fun y : Leaf => if t.testBit y.val then F.arrow x y else 0) tips

def matching (F : Flow) (s t : ℕ) : List Leaf → ℕ
  | [] => F.live
  | x :: xs =>
    let m := F.matching s t xs
    if s.testBit x.val then m &&& F.pull t x else minus m (F.pull t x)

def aligns (F : Flow) (s t : ℕ) : ℕ :=
  F.matching s t tips ||| F.matching (s ^^^ 255) t tips

def routes (F : Flow) (ss ts : List ℕ) (dest : ℕ → ℕ) : Bool :=
  ss.all fun s => included F.live (unite (fun t => dest t &&& F.aligns s t) ts)

theorem pull_iff (h : F.Runs j e) (x : Leaf) :
    Has (F.pull t x) j ↔ Has t (e x).val := by
  rw [pull,has_unite]
  constructor
  · rintro ⟨y,_,hxy⟩
    split at hxy
    · rename_i mem
      rw [(h.2 _ _).mp hxy]
      exact mem
    · exact (has_zero hxy).elim
  intro hit
  refine ⟨e x,mem_tips _,?_⟩
  unfold Has at hit
  rw [if_pos hit]
  exact (h.2 _ _).mpr rfl

theorem matching_ok (h : F.Runs j e) {xs : List Leaf} (hit : Has (F.matching s t xs) j) :
    ∀ x ∈ xs, s.testBit x.val = t.testBit (e x).val := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [matching] at hit
    have both : Has (F.matching s t xs) j ∧ s.testBit x.val = t.testBit (e x).val := by
      split at hit
      · rename_i hx
        obtain ⟨prev,mem⟩ := has_and.mp hit
        exact ⟨prev,hx.trans ((pull_iff h x).mp mem).symm⟩
      · rename_i hx
        obtain ⟨prev,mem⟩ := has_minus.mp hit
        exact ⟨prev,Bool.eq_iff_iff.mpr (iff_of_false hx (fun z => mem ((pull_iff h x).mpr z)))⟩
    intro y hy
    rcases List.mem_cons.mp hy with rfl|hy
    · exact both.2
    exact ih both.1 _ hy

def Carries (e : Leaf ≃ Leaf) (s t : ℕ) : Prop :=
  ∀ x y, s.testBit x.val ≠ s.testBit y.val → t.testBit (e x).val ≠ t.testBit (e y).val

theorem align_ok (h : F.Runs j e) (hit : Has (F.aligns s t) j) : Carries e s t := by
  have flip (x : Leaf) : (s ^^^ 255).testBit x.val = !s.testBit x.val := by
    have hx : (255 : ℕ).testBit x.val = true := by fin_cases x <;> decide
    rw [Nat.testBit_xor,hx]
    cases s.testBit x.val <;> rfl
  intro x y ne eq
  rcases has_or.mp hit with forward|backward
  · have same := matching_ok h forward
    exact ne ((same x (mem_tips _)).trans (eq.trans (same y (mem_tips _)).symm))
  have same := matching_ok h backward
  have opp := (same x (mem_tips _)).trans (eq.trans (same y (mem_tips _)).symm)
  rw [flip,flip] at opp
  exact ne (by simpa using congrArg Bool.not opp)

theorem routed (h : F.Runs j e) {ss ts : List ℕ} {dest : ℕ → ℕ}
    (ok : F.routes ss ts dest = true) (hs : s ∈ ss) :
    ∃ t ∈ ts, Has (dest t) j ∧ Carries e s t := by
  have sub := List.all_eq_true.mp ok s hs
  obtain ⟨t,ht,hit⟩ := has_unite.mp (included_sound sub h.1)
  exact ⟨t,ht,(has_and.mp hit).1,align_ok h (has_and.mp hit).2⟩

theorem Carries.fails (h : Carries e s t) {c : Column}
    (bad : Binary.fails univ (leaves s) (c ∘ e)) : Binary.fails univ (leaves t) c := by
  have go {a} (div : Bridge.Divides univ (cut (leaves s)) (c ∘ e) a) :
      Bridge.Divides univ (cut (leaves t)) c a := by
    obtain ⟨u,_,v,_,x,y,ne⟩ := div
    rw [Incidence.cut_leaves,Incidence.cut_leaves] at ne
    exact ⟨e u,mem_univ _,e v,mem_univ _,x,y,by simpa using h u v ne⟩
  obtain ⟨a,b,x,y,ne⟩ := bad
  exact ⟨a,b,go x,go y,ne⟩

end Flow

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## Sweep -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
A family of permutations preserving the reference maps every rejected
column to a tested pivot. State names are immaterial. We independently
check all ordered pairs of leaves for the claimed identifications.
-/

namespace Flow

def agreement (F : Flow) (A : Album) (x y : Leaf) : ℕ :=
  unite (fun a =>
    F.arrow x a &&& unite (fun b => F.arrow y b &&& A.same a b) tips) tips

def group (F : Flow) (A : Album) (m : ℕ) (g : ℕ × ℕ) : Bool :=
  m.testBit g.1 && A.live.testBit g.1 &&
    tips.all fun x => tips.all fun y =>
      let w := F.agreement A x y
      if (A.same x y).testBit g.1 then included g.2 w else (g.2 &&& w) == 0

def sort (F : Flow) (A : Album) (m : ℕ) (gs : List (ℕ × ℕ)) : Bool :=
  included F.live (unite Prod.snd gs) && gs.all (F.group A m)

variable {F : Flow} {A : Album} {e : Leaf ≃ Leaf} {j m : ℕ}
    {gs : List (ℕ × ℕ)} {c : Column}

theorem agrees (h : F.Runs j e) (x y : Leaf) :
    Has (F.agreement A x y) j ↔ Has (A.same (e x) (e y)) j := by
  simp [agreement,h.2,eq_comm (a := e x),eq_comm (a := e y)]

theorem group_ok (h : F.Runs j e) (hc : A.Codes c j)
    {g : ℕ × ℕ} (ok : F.group A m g = true) (mem : Has g.2 j) :
    Has m g.1 ∧ A.Codes (c ∘ e) g.1 := by
  obtain ⟨hit,all⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨tested,live⟩ := Bool.and_eq_true_iff.mp hit
  refine ⟨tested,live,?_⟩
  intro x y
  have eq := List.all_eq_true.mp (List.all_eq_true.mp all x (mem_tips _)) y (mem_tips _)
  change Has (A.same x y) g.1 ↔ c (e x) = c (e y)
  rw [← hc.2,← agrees h]
  dsimp only at eq
  split at eq
  · rename_i r
    exact iff_of_true r (included_sound eq mem)
  · rename_i r
    exact iff_of_false r (separate_bits (eq_of_beq eq) mem)

theorem sort_ok (h : F.Runs j e) (hc : A.Codes c j) (ok : F.sort A m gs = true) :
    ∃ p, Has m p ∧ A.Codes (c ∘ e) p := by
  obtain ⟨inc,all⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨g,hg,member⟩ := has_unite.mp (included_sound inc h.1)
  exact ⟨_,group_ok h hc (List.all_eq_true.mp all g hg) member⟩

end Flow

namespace Incidence

def sweep (I : Incidence) (r : Panel) (m : ℕ) (F : Flow) (gs : List (ℕ × ℕ)) : Bool :=
  F.check && included (I.misses r &&& I.A.live) F.live &&
    F.routes r r (fun _ => F.live) && F.sort I.A m gs

def reference (I : Incidence) (r : Panel) (F : Flow) : Bool :=
  F.check && F.routes r (indexes 128) I.S.node

variable {F : Flow} {r : Panel} {I : Incidence} {m j : ℕ}
  {gs : List (ℕ × ℕ)} {c : Column}

theorem sweep_ok (ok : I.sweep r m F gs = true) (hc : I.A.Codes c j) (reject : Has (I.misses r) j) :
    ∃ (e : Leaf ≃ Leaf) (p : ℕ), Has m p ∧ I.A.Codes (c ∘ e) p ∧
      ∀ a : Column, Fits r a → Fits r (a ∘ e) := by
  simp only [sweep,Bool.and_eq_true] at ok
  obtain ⟨⟨⟨valid,sub⟩,move⟩,cov⟩ := ok
  obtain ⟨e,he⟩ := Flow.runs valid (included_sound sub (has_and.mpr ⟨reject,hc.1⟩))
  obtain ⟨p,hp,code⟩ := Flow.sort_ok he hc cov
  refine ⟨e,p,hp,code,?_⟩
  intro a ha s hs bad
  obtain ⟨t,ht,_,align⟩ := Flow.routed he move hs
  exact ha t ht (align.fails bad)

theorem reference_ok (ok : I.reference r F = true) (hy : Has F.live j) :
    ∃ e : Leaf ≃ Leaf, ∀ a : Column, accepts univ (I.S.tree j) a → Fits r (a ∘ e) := by
  obtain ⟨valid,move⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨e,he⟩ := Flow.runs valid hy
  refine ⟨e,?_⟩
  intro a ha s hs bad
  obtain ⟨t,ht,ty,align⟩ := Flow.routed he move hs
  exact ha _ ((Forest.mem_tree (mem_indexes.mp ht)).mpr ty) (align.fails bad)

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine

/-! ## AssemblyEight -/

open Finset
namespace Bio.perfect_phylogeny_local_obstructions_four_states.Machine
open Binary

/-!
Start with an arbitrary obstruction, choose any one of its columns
and a tree displaying the others, and apply the two relabellings.
This yields a checked trial with no rank restriction on the pivot.
-/
namespace Incidence

def change {β : Type} (M : β → Column) (e : Leaf ≃ Leaf) : β → Column :=
  fun i => M i ∘ e

def RootBound (I : Incidence) (mask : ℕ) : Prop :=
  ∀ (β : Type) [DecidableEq β] (B : Finset β) (M : β → Column) (b : β),
    Cover.Obstruction univ B M → b ∈ B → ∀ y, Has mask y →
      (∀ a ∈ B.erase b, accepts univ (I.S.tree y) (M a)) → Outcome B M b

variable {β : Type} {B : Finset β} {M : β → Column} {b : β} {e : Leaf ≃ Leaf}
    {I : Incidence} {r : Panel} {m n : ℕ} {F G : Flow} {gs : List (ℕ × ℕ)}

theorem Outcome.original (h : Outcome B (change M e) b) : Outcome B M b := by
  have eq : univ.image (change M e b) = univ.image (M b) := by
    ext x
    constructor
    · intro hx
      obtain ⟨i,_,rfl⟩ := mem_image.mp hx
      exact mem_image.mpr ⟨e i,mem_univ _,rfl⟩
    intro hx
    obtain ⟨i,_,rfl⟩ := mem_image.mp hx
    exact mem_image.mpr ⟨e.symm i,mem_univ _,by simp [change]⟩
  exact ⟨h.1,fun size => eq ▸ h.2 size⟩

theorem change_obstruction [DecidableEq β] (e : Leaf ≃ Leaf)
    (h : Cover.Obstruction univ B M) : Cover.Obstruction univ B (change M e) :=
  (Cover.obstruction_relabel B M e (fun _ => Equiv.refl _)).mpr h

theorem use_pivot [DecidableEq β] (h : I.Sound) (bg : I.background = true)
    (hr : I.tag r = true) (cover : I.Clears r m)
    (auto : I.sweep r m F gs = true)
    (obs : Cover.Obstruction univ B M) (hb : b ∈ B)
    (fit : ∀ a ∈ B.erase b, Fits r (M a)) : Outcome B M b := by
  choose z hz using fun a => Album.represents h.columns (M a)
  have miss : Has (I.misses r) (z b) := by
    by_contra good
    obtain ⟨y,live,work⟩ := tag_works h bg hr
    apply obs.1
    refine (compatible h).mpr ⟨y,live,?_⟩
    intro a ha
    apply ((grant_iff (y := y) h (hz a)).mp (work (z a) ?_)).2
    by_cases ne : a = b
    · exact ne.symm ▸ good
    exact (misses_iff h hr (hz a)).mpr (fit a (mem_erase.mpr ⟨ne,ha⟩))
  obtain ⟨e,p,hp,code,move⟩ := sweep_ok auto (hz b) miss
  exact (cover β B (change M e) b p hp code (change_obstruction e obs) hb
    (fun a ha => move _ (fit a ha))).original

theorem root_bound (h : I.Sound) (bg : I.background = true)
    (hr : I.tag r = true) (cover : I.Clears r m)
    (auto : I.sweep r m F gs = true) (base : I.reference r G = true) :
    I.RootBound G.live := by
  intro β inst B M b obs hb y hy acc
  obtain ⟨e,move⟩ := reference_ok base hy
  exact (use_pivot h bg hr cover auto (change_obstruction e obs) hb
    (fun a ha => move _ (acc a ha))).original

theorem RootBound.join (u : I.RootBound m) (v : I.RootBound n) : I.RootBound (m ||| n) := by
  intro β inst B M b obs hb y hy
  rcases has_or.mp hy with x|x
  · exact u β B M b obs hb y x
  exact v β B M b obs hb y x

theorem conclude (h : I.Sound) (total : included I.S.live m = true)
    (all : I.RootBound m) : EightCoverCheck := by
  apply check_iff_obstructions.mpr
  intro B obs
  have point (b) (hb : b ∈ B) : Outcome B id b := by
    obtain ⟨y,live,shown⟩ := (compatible h).mp (obs.2 b hb)
    exact all Column B id b obs hb y (included_sound total live) shown
  constructor
  · by_contra! high
    obtain ⟨b,hb⟩ := card_pos.mp (show 0 < B.card by omega)
    exact Nat.not_le.mpr high (point _ hb).1
  exact fun size b hb => (point b hb).2 size

end Incidence

end Bio.perfect_phylogeny_local_obstructions_four_states.Machine
```

### certify.py

SHA-256 `a8f462e2c8f52c157f6d3dcfa0f1a9831e8d0755957103b58690e3a4faa12726`

```python
"""Generate candidate Lean data for the eight-leaf theorem.

Python only constructs the data. All logical implications and all checks
of the generated data are proved by Lean, using kernel reduction.
"""
from functools import cache
from itertools import permutations, product
from pathlib import Path

N = 8
X = (1 << N) - 1
ROOT = X >> 1
LEAVES = tuple(range(N))
ROOT_STEM = tuple(1 << x for x in range(N - 1))
NAME = 'Bio.perfect_phylogeny_local_obstructions_four_states.Machine'
OUT = Path(__file__).parent


def export(name, deps, body):
    imports = ''.join('import ' + d + '\n' for d in deps)
    text = imports + '\nnamespace ' + NAME + '\n\n' + body + '\n\nend ' + NAME + '\n'
    path = OUT / (name + '.lean')
    path.write_text(text)
    print(name, len(text.encode()), 'bytes', flush=True)


def num(n):
    return hex(n) if n > 9999 else str(n)


def balanced(values, lo, hi, var):
    if lo + 1 == hi:
        return values[lo]
    mid = (lo + hi) // 2
    return ('(if ' + var + ' < ' + str(mid) + ' then\n' +
            balanced(values, lo, mid, var) + ' else\n' +
            balanced(values, mid, hi, var) + ')')


def tabulate(name, values, typ='ℕ'):
    values = [num(n) if isinstance(n, int) else str(n) for n in values]
    return ('def ' + name + ' (k : ℕ) : ' + typ + ' :=\n  ' +
            balanced(values, 0, len(values), 'k').replace('\n', '\n  ') + '\n')


def test(name, expr, heartbeats=50000000):
    return ('set_option maxHeartbeats ' + str(heartbeats) + ' in\n'
            'set_option maxRecDepth 8192 in\n'
            'theorem ' + name + ' : ' + expr + ' = true := by decide +kernel\n')


def bits(w):
    while w:
        yield w & -w
        w &= w - 1


def options(s):
    if s == 0:
        return []
    a = s & (s - 1)
    out = []
    while a:
        out.append(a)
        a = (a - 1) & s & (s-1)
    return out


@cache
def trees(s):
    if not s & (s - 1):
        return [()]
    out = []
    for a in options(s):
        for p, q in product(trees(a), trees(s ^ a)):
            out.append(p + q + (() if s == ROOT else (s,)))
    return out


TT = trees(ROOT)
assert len(TT) == 10395
FULL = (1 << len(TT)) - 1
NODES = [0] * (ROOT + 1)
for y, splits in enumerate(TT):
    for s in splits:
        NODES[s] |= 1 << y
for s in (0, ROOT, *ROOT_STEM):
    NODES[s] = FULL


def forest():
    body = '\n'.join([
        tabulate('treeNode', NODES),
        tabulate('treeParts', [options(s) for s in range(ROOT+1)], 'List ℕ'),
        'def forest : Forest := ⟨treeNode 0, treeNode, treeParts⟩\n',
        test('tree_valid', 'forest.check'),
        test('tree_complete', 'forest.complete'),
        '#print axioms tree_valid\n#print axioms tree_complete'
    ])
    export('TreeData', ['Certificate'], body)


def words(word=(), k=0):
    if len(word) == N:
        yield word
    else:
        for i in range(min(k+1, 4)):
            yield from words(word+(i,), max(k, i+1))


def union(xs):
    a = 0
    for x in xs:
        a |= x
    return a


def equal(word, s):
    return sum(1 << x for x in LEAVES if word[x] == s)


def blocks(word):
    return [equal(word, i) for i in range(max(word)+1)]


def fails(part, s):
    return sum(bool(b & s and b & ~s) for b in part) > 1


PP = list(words())
B = list(map(blocks, PP))
assert len(PP) == 2795
ALL = (1 << len(PP)) - 1
SAME = [sum(1 << j for j, p in enumerate(PP) if p[x] == p[y])
        for x in LEAVES for y in LEAVES]
BAD = [sum(1 << j for j, bb in enumerate(B) if fails(bb, s))
       for s in range(ROOT+1)]
REJECT = [union(BAD[s] for s in ss) for ss in TT]
GRANT = [FULL ^ union(NODES[s] for s in range(ROOT+1) if BAD[s] >> j & 1)
         for j in range(len(PP))]
assert all((ALL ^ t).bit_count() == 245 for t in REJECT)


def columns():
    body = '\n'.join([
        tabulate('sameBits', SAME),
        'def album : Album := ⟨sameBits 0, fun x y => sameBits (8*x.val + y.val)⟩\n',
        tabulate('failsAt', BAD),
        'def table : Incidence := ⟨forest, album, failsAt⟩\n',
        test('columns_valid', 'album.check'),
        test('tables_agree', 'table.coherent'),
        'theorem table_sound : table.Sound :=\n'
        '  ⟨tree_valid, tree_complete, columns_valid, tables_agree⟩\n',
        '#print axioms table_sound'
    ])
    export('ColumnData', ['TreeData'], body)


REFS = [(3, 7, 15, 31, 63), (3, 7, 15, 48, 63),
        (3, 7, 24, 31, 63), (3, 12, 15, 48, 63)]
INDEX = {tuple(sorted(t)): y for y, t in enumerate(TT)}
RID = [INDEX[t] for t in REFS]


def indices(w):
    return [b.bit_length()-1 for b in bits(w)]


@cache
def domains(r):
    elig = ALL ^ REJECT[RID[r]]
    return [FULL ^ union(GRANT[c] for c in indices(elig & v)) for v in BAD]


def duals():
    body = '\n'.join([
        test('background_ok', 'table.background'),
        *['def base' + str(r) + ' : List ℕ := ' + str(list(t)) + '\n' +
          test('base_valid' + str(r), 'table.tag base' + str(r))
          for r, t in enumerate(REFS)]
    ])
    export('Bases', ['ColumnData'], body)
    for r, y in enumerate(RID):
        ids = ','.join(map(str,indices(ALL ^ REJECT[y])))
        body = '\n'.join([
            tabulate('dom' + str(r), domains(r)),
            'def elig' + str(r) + ' : List ℕ := [' + ids + ']\n',
            test('dual_valid' + str(r), f'table.dual base{r} dom{r} elig{r}'),
            f'theorem dominates{r} : table.Dominates base{r} dom{r} :=\n'
            f'  Incidence.dual_ok dual_valid{r}\n',
            f'#print axioms dominates{r}'
        ])
        export('Dual' + str(r), ['Bases'], body)


def transform(s, q):
    out = sum(1 << q[i] for i in indices(s))
    return out if out <= ROOT else X ^ out


@cache
def symmetries(r):
    t = REFS[r]
    return [q for q in permutations(LEAVES) if all(transform(s, q) in t for s in t)]


def normal(p):
    d = {}
    return tuple(d.setdefault(x, len(d)) for x in p)


PID = {p:j for j,p in enumerate(PP)}


def move(p, q):
    return PID[normal(PP[p][x] for x in q)]


@cache
def orbits(r):
    done = set()
    reps = {}
    for p in indices(REJECT[RID[r]]):
        if p in done:
            continue
        orb = {}
        for q in symmetries(r):
            j = move(p, q)
            orb[j] = tuple(q.index(x) for x in LEAVES)
        assert not done.intersection(orb)
        done.update(orb)
        reps[p] = orb
    assert len(done) == 2550
    return reps


def minimal_rows(r, p):
    elig = ALL ^ REJECT[RID[r]]
    seen = {REJECT[y] & elig: y for y in indices(GRANT[p])}
    rows = {}
    for b in sorted(seen, key=lambda x: (x.bit_count(), x)):
        if not any(t & b == t for t in rows):
            rows[b] = seen[b]
    assert len(rows) > 0
    return rows


def trace(masks, r, k):
    n = len(masks)
    elig = ALL ^ REJECT[RID[r]]
    patt = {sum(((row >> b) & 1) << i for i,row in enumerate(masks))
            for b in indices(elig)}
    by_row = {1 << i: {q for q in patt if q >> i & 1} for i in range(n)}
    nodes, depth = 0, 0

    def go(opened, candidates, private, d):
        nonlocal nodes, depth
        depth = max(depth, d)
        if opened.bit_count() + len(private) < k or 0 in private:
            return 0
        assert opened
        i = min(bits(opened), key=lambda j: len(by_row[j] & candidates))
        opts = sorted(by_row[i] & candidates, key=lambda q:(-q.bit_count(),q))
        frames = []
        for q in opts:
            nodes += 1
            candidates.remove(q)
            yes = go(opened & ~q, candidates.copy(),
                     [opened & q] + [v & ~q for v in private], d+1)
            assert yes.bit_length() < (1 << 24)
            frames.append((q, yes))
            d += 1
        depth = max(depth, d)
        word = ((i.bit_length() - 1) << 1) | 1
        for q, yes in reversed(frames):
            a = yes.bit_length()
            word = (word << (n+25+a)) | (yes << (n+25)) | (a << (n+1)) | (q << 1)
        return word

    word = go((1 << n) - 1, set(patt), [], 1)
    assert depth <= 256
    return word, nodes, depth


@cache
def case(r, p):
    k = 4 if max(PP[p]) < 3 else 5
    rows = minimal_rows(r,p)
    word, nodes, depth = trace(list(rows),r,k)
    return (p, k, [list(TT[t]) for t in rows.values()], word, nodes, depth)


def stats(r):
    tests = [case(r,p) for p in orbits(r)]
    print('r',r,'cases',len(tests),'rows',sum(len(t) for _,_,t,*_ in tests),
          'nodes', sum(t[4] for t in tests), 'depth', max(t[5] for t in tests),
          'bits', sum(t[3].bit_length() for t in tests), flush=True)
    return tests


def trial(t):
    p, k, tags, w, nodes, d = t
    witness = 'none'
    if k == 5:
        four = [PP[p].index(x) for x in range(4)]
        witness = 'some ⟨' + ','.join(map(str,four)) + '⟩'
    return ('⟨' + str(p) + ', ' + witness + ', ' + str(tags).replace(' ', '') +
            ', ' + num(w) + '⟩')


def batches(tests, weight_limit=2300):
    batch, total = [], 0
    for t in sorted(tests, key=lambda x:-x[4]):
        weight = t[4] + 45 + 5*len(t[2])
        if total+weight > weight_limit and batch:
            yield batch
            batch, total = [], 0
        batch.append(t)
        total += weight
    if batch:
        yield batch


def both(names):
    if len(names) == 1:
        return names[0]
    m = len(names)//2
    return '(Incidence.Clears.join ' + both(names[:m]) + ' ' + both(names[m:]) + ')'


def replay(r):
    tests = stats(r)
    jobs = list(batches(tests))
    text = []
    results = []
    for i, batch in enumerate(jobs):
        suffix = str(r) + '_' + str(i)
        mask = sum(1 << t[0] for t in batch)
        seq = ',\n  '.join(map(trial,batch))
        text.append(f'def jobs{suffix} : List Incidence.Trial := [\n  {seq}]\n')
        text.append(test('played'+suffix, f'table.batch base{r} dom{r} jobs{suffix} {num(mask)}', 200000000))
        text.append(f'theorem covers{suffix} : table.Clears base{r} {num(mask)} :=\n'
                    f'  Incidence.batch_ok table_sound background_ok base_valid{r} dominates{r} played{suffix}\n')
        results.append('covers'+suffix)
    text.append(f'def pivots{r} : ℕ := {num(sum(1<<p for p in orbits(r)))}\n')
    text.append('set_option maxHeartbeats 3000000 in\n'
                f'theorem covered{r} : table.Clears base{r} pivots{r} :=\n  {both(results)}\n')
    text.append('#print axioms covered'+str(r))
    export('Cases'+str(r), ['Dual'+str(r)], '\n'.join(text))


def routes(name, mappings):
    live = sum(1 << y for y in mappings)
    arrows = [0]*64
    for bit, q in mappings.items():
        for i,j in enumerate(q):
            arrows[i*8+j] |= (1 << bit)
    return (tabulate(name+'Arrow', arrows) +
            f'\ndef {name} : Flow := ⟨{num(live)}, fun x y => {name}Arrow (8*x.val + y.val)⟩\n')


def tree_orbit(r):
    t = REFS[r]
    return {INDEX[tuple(sorted(transform(s, q) for s in t))]: q
            for q in permutations(LEAVES)}


def permutations_data(r):
    tr = tree_orbit(r)
    os = orbits(r)
    pix = {j:q for p,orb in os.items() for j,q in orb.items()}
    for p, orb in os.items():
        assert all(move(j,q)==p for j,q in orb.items())
    print('shape', r, 'labelled',len(tr),'orbits',len(os),'pivots',len(pix),flush=True)
    l = ('def groups' + str(r) + ' : List (ℕ × ℕ) := [\n  ' +
         ',\n  '.join(f'({p}, {num(sum(1<<j for j in orb))})' for p,orb in os.items()) +
         ']\n')
    body = '\n'.join([
        routes('trees'+str(r),tr),
        routes('moves'+str(r),pix),
        l,
        test(f'certify_trees{r}', f'table.reference base{r} trees{r}'),
        test(f'certify_moves{r}', f'table.sweep base{r} pivots{r} moves{r} groups{r}'),
        f'#print axioms certify_trees{r}\n#print axioms certify_moves{r}'
    ])
    export('Relabel'+str(r),['Cases'+str(r)],body)


if __name__ == '__main__':
    forest()
    columns()
    duals()
    for r in range(4):
        replay(r)
        permutations_data(r)
```

### Sharp.lean

SHA-256 `05c4688eef264b6bd91f1e3166299b6a700dd6ac2da3aedda27326b98b902897`

```lean
import Relabel0
import Relabel1
import Relabel2
import Relabel3

/-!
Sharp five-character locality for finite complete four-state characters.
All finite checks below are Lean theorems with no computational premise.
-/
namespace Bio.perfect_phylogeny_local_obstructions_four_states
open Machine

theorem eight_certificate : EightCoverCheck := by
  have a := Incidence.root_bound table_sound background_ok base_valid0 covered0
    certify_moves0 certify_trees0
  have b := Incidence.root_bound table_sound background_ok base_valid1 covered1
    certify_moves1 certify_trees1
  have c := Incidence.root_bound table_sound background_ok base_valid2 covered2
    certify_moves2 certify_trees2
  have d := Incidence.root_bound table_sound background_ok base_valid3 covered3
    certify_moves3 certify_trees3
  exact Incidence.conclude table_sound (by decide +kernel) ((a.join b).join (c.join d))

theorem sharp_four_states :
    TreeSufficient 5 ∧ ∀ k, TreeSufficient k → 5 ≤ k :=
  threshold_on_eight eight_certificate

theorem four_state_locality {α β : Type} (X : Finset α) (C : Finset β)
    (M : β → α → Fin 4) :
    TreeDisplay X C M ↔ ∀ D ⊆ C, D.card ≤ 5 → TreeDisplay X D M :=
  sharp_four_states.1 X C M

#print axioms eight_certificate
#print axioms sharp_four_states
#print axioms four_state_locality

end Bio.perfect_phylogeny_local_obstructions_four_states
```

### Graph.lean

SHA-256 `3047f1ce268ff09c49a0e248ce81a08d605965c6594bebb092b4ff304ee28757`

```lean
import Mathlib.Combinatorics.SimpleGraph.Acyclic
import Sharp

/-! Perfect phylogeny in the graph formulation. Taxa may also be internal vertices. -/

open Finset SimpleGraph
namespace Bio.perfect_phylogeny_local_obstructions_four_states

/-- Taxa can be any distinct vertices. Every nonempty state class must
be connected in the induced subgraph. We allow an arbitrary vertex type. -/
def GraphDisplay {α β : Type} (X : Finset α) (C : Finset β) (M : β → α → Fin 4) : Prop :=
  ∃ (V : Type) (G : SimpleGraph V), G.IsTree ∧ ∃ e : ↥X ↪ V,
    ∀ i ∈ C, ∃ g : V → Fin 4, (∀ x : ↥X, g (e x) = M i x.val) ∧
      ∀ a, (G.induce {z | g z = a}).Preconnected

namespace GraphProof

variable {V : Type} {G : SimpleGraph V} {x y : V}

theorem boundary (p : G.Walk x y) (P : V → Prop) (hx : P x) (hy : ¬ P y) :
    ∃ u v, G.Adj u v ∧ P u ∧ ¬ P v ∧ s(u,v) ∈ p.edges := by
  obtain ⟨d,hd,h₁,h₂⟩ := p.exists_boundary_dart {z | P z} hx hy
  exact ⟨d.fst,d.snd,d.adj,h₁,h₂,List.mem_map.mpr ⟨d,hd,rfl⟩⟩

/-- At most one undirected edge changes the value. Constant cuts are allowed. -/
def Thin (G : SimpleGraph V) (f : V → Bool) : Prop :=
  ∀ ⦃u v w z⦄, G.Adj u v → G.Adj w z → f u ≠ f v → f w ≠ f z → s(u,v) = s(w,z)

theorem inside {f g : V → Bool} (hc : G.Connected) (hf : Thin G f)
    {b : Bool} (hx : f x = b) (hy : f y = b) (hd : g x ≠ g y) :
    ∃ u v, G.Adj u v ∧ f u = b ∧ f v = b ∧ g u ≠ g v := by
  obtain ⟨p⟩ := hc x y
  obtain ⟨u,v,a,⟨fu,gu⟩,nv,_⟩ := boundary p (fun z => f z = b ∧ g z = g x)
    ⟨hx,rfl⟩ (fun h => hd h.2.symm)
  obtain ⟨w,z,c,⟨fw,gw⟩,nz,_⟩ := boundary p.reverse (fun z => f z = b ∧ g z = g y)
    ⟨hy,rfl⟩ (fun h => hd h.2)
  by_cases hv : f v = b
  · exact ⟨u,v,a,fu,hv,fun h => nv ⟨hv,h.symm.trans gu⟩⟩
  by_cases hz : f z = b
  · exact ⟨w,z,c,fw,hz,fun h => nz ⟨hz,h.symm.trans gw⟩⟩
  have he := hf a c (fun h => hv (h.symm.trans fu)) (fun h => hz (h.symm.trans fw))
  rcases Sym2.eq_iff.mp he with ⟨rfl,_⟩ | ⟨rfl,_⟩
  · exact (hd (gu.symm.trans gw)).elim
  · exact (hz fu).elim

theorem no_four {f g : V → Bool} (hc : G.Connected) (hf : Thin G f) (hg : Thin G g)
    {z w : V} (hx : f x = true) (hy : f y = true) (hz : f z = false) (hw : f w = false)
    (a : g x = true) (b : g y = false) (c : g z = true) (d : g w = false) : False := by
  obtain ⟨u,v,h,fu,fv,gv⟩ := inside (g := g) hc hf hx hy (by simp [a,b])
  obtain ⟨r,t,k,fr,ft,gt⟩ := inside (g := g) hc hf hz hw (by simp [c,d])
  rcases Sym2.eq_iff.mp (hg h k gv gt) with ⟨rfl,_⟩ | ⟨rfl,_⟩
  · simp [fu] at fr
  · simp [fu] at ft

theorem cut_exists (h : G.IsTree) {g : V → Fin 4} (hd : g x ≠ g y) :
    ∃ u v, G.Adj u v ∧ g u ≠ g v ∧ ¬ (G.deleteEdges {s(u,v)}).Reachable x y := by
  classical
  obtain ⟨p,_,unique⟩ := h.existsUnique_path x y
  obtain ⟨u,v,adj,hu,hv,he⟩ := boundary p (fun z => g z = g x) rfl hd.symm
  refine ⟨u,v,adj,fun e => hv (e.symm.trans hu),?_⟩
  intro r
  obtain ⟨q,hq⟩ := reachable_deleteEdges_iff_exists_walk.mp r
  have eq := unique (q.toPath : G.Walk x y) q.toPath.isPath
  apply hq
  apply q.edges_toPath_subset_edges
  rwa [eq]

end GraphProof

end Bio.perfect_phylogeny_local_obstructions_four_states

open Finset SimpleGraph
namespace Bio.perfect_phylogeny_local_obstructions_four_states

namespace GraphProof

variable {V : Type} {G : SimpleGraph V} {x y : V}

theorem separate (h : G.IsTree) {g : V → Fin 4}
    (hc : ∀ a, (G.induce {z | g z = a}).Preconnected)
    {a b : Fin 4} (hd : a ≠ b) :
    ∃ f : V → Bool, Thin G f ∧ (∀ z, g z = a → f z = true) ∧ (∀ z, g z = b → f z = false) := by
  classical
  by_cases ha : ∃ x, g x = a
  swap
  · exact ⟨fun _ => false,fun _ _ _ _ _ _ hn => (hn rfl).elim,
      fun z hz => (ha ⟨z,hz⟩).elim,fun _ _ => rfl⟩
  by_cases hb : ∃ y, g y = b
  swap
  · exact ⟨fun _ => true,fun _ _ _ _ _ _ hn => (hn rfl).elim,
      fun _ _ => rfl,fun z hz => (hb ⟨z,hz⟩).elim⟩
  obtain ⟨x,hx⟩ := ha
  obtain ⟨y,hy⟩ := hb
  obtain ⟨u,v,_,hne,hcut⟩ := cut_exists (x := x) (y := y) (g := g) h (by rwa [hx,hy])
  let D := G.deleteEdges {s(u,v)}
  let f := fun z => decide (D.Reachable x z)
  have change : ∀ ⦃r t⦄, G.Adj r t → f r ≠ f t → s(r,t) = s(u,v) := by
    intro r t adj ne
    by_contra neq
    have step : D.Adj r t := deleteEdges_adj.mpr ⟨adj,fun eq => neq eq⟩
    have iff : D.Reachable x r ↔ D.Reachable x t :=
      ⟨fun p => p.trans step.reachable,fun p => p.trans step.symm.reachable⟩
    exact ne (by simp only [f,iff])
  have same : ∀ {l r : V}, g l = g r → f l = f r := by
    intro l r e
    by_contra ne
    obtain ⟨p⟩ := hc (g l) ⟨l,rfl⟩ ⟨r,e.symm⟩
    obtain ⟨z,w,hzw,hz,hw,_⟩ := boundary p (fun t => f t.val = f l) rfl (fun h => ne h.symm)
    have hed := change (induce_adj.mp hzw) (fun h' => hw (h'.symm.trans hz))
    have label : g z.val = g w.val := Eq.trans z.property (Eq.symm w.property)
    rcases Sym2.eq_iff.mp hed with ⟨ez,ew⟩ | ⟨ez,ew⟩
    · rw [ez,ew] at label
      exact hne label
    · rw [ez,ew] at label
      exact hne label.symm
  have fx : f x = true := decide_eq_true (Reachable.refl x)
  have fy : f y = false := decide_eq_false hcut
  exact ⟨f,fun _ _ _ _ adj₁ adj₂ p q => (change adj₁ p).trans (change adj₂ q).symm,
    fun _ e => (same (e.trans hx.symm)).trans fx,fun _ e => (same (e.trans hy.symm)).trans fy⟩

theorem to_cuts {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4}
    (h : GraphDisplay X C M) : Compatible X C M := by
  classical
  obtain ⟨V,G,t,e,H⟩ := h
  let pull (f : V → Bool) (x : α) := if hx : x ∈ X then f (e ⟨x,hx⟩) else false
  have ep (f : V → Bool) (x : α) (hx : x ∈ X) : pull f x = f (e ⟨x,hx⟩) := dif_pos hx
  refine ⟨{p | ∃ f, Thin G f ∧ pull f = p},?_,?_⟩
  · rintro _ ⟨f,hf,rfl⟩ _ ⟨g,hg,rfl⟩ x hx y hy z hz w hw
    simp only [ep _ x hx, ep _ y hy, ep _ z hz, ep _ w hw]
    exact no_four t.connected hf hg
  · intro i hi a b hd
    obtain ⟨g,hg,hc⟩ := H i hi
    obtain ⟨f,hf,p,q⟩ := separate t hc hd
    refine ⟨pull f,⟨f,hf,rfl⟩,?_⟩
    intro x hx
    rw [ep _ x hx]
    exact ⟨fun ha => p _ ((hg ⟨x,hx⟩).trans ha),fun hb => q _ ((hg ⟨x,hx⟩).trans hb)⟩

end GraphProof

end Bio.perfect_phylogeny_local_obstructions_four_states

open Finset SimpleGraph
namespace Bio.perfect_phylogeny_local_obstructions_four_states

namespace GraphProof

variable {α : Type} {X : Finset α} {F : Finset (Finset α)}

def Parent (x y : ↥F) : Prop :=
  x.val ⊂ y.val ∧ ∀ z : ↥F, x.val ⊂ z.val → y.val ⊆ z.val

def graph (F : Finset (Finset α)) : SimpleGraph ↥F where
  Adj x y := Parent x y ∨ Parent y x
  symm := ⟨fun _ _ h => h.symm⟩
  loopless := ⟨fun x h => ((ssubset_def.mp (Or.elim h id id).1).2 (Subset.refl x.val))⟩

theorem parent_exists (hf : Hierarchy X F) {x y : ↥F} (h : x.val ⊂ y.val) :
    ∃ z : ↥F, Parent x z := by
  classical
  let A := F.filter fun t => x.val ⊂ t
  have ha : A.Nonempty := ⟨y.val,mem_filter.mpr ⟨y.property,h⟩⟩
  obtain ⟨z,hz,hmin⟩ := Finset.exists_min_image A Finset.card ha
  obtain ⟨zf,xz⟩ := mem_filter.mp hz
  have xne : X.Nonempty := by
    obtain ⟨u,hu,_⟩ := exists_mem_notMem_of_card_lt_card (card_lt_card h)
    exact ⟨u,hf.sub _ y.property hu⟩
  obtain ⟨u,hu⟩ := hf.live _ x.property xne
  refine ⟨⟨z,zf⟩,xz,?_⟩
  intro t ht
  change z ⊆ t.val
  rcases hf.nested z zf _ t.property u ((ssubset_def.mp xz).1 hu)
      ((ssubset_def.mp ht).1 hu) with e | e
  · exact e
  · by_contra hn
    have le := hmin t.val (mem_filter.mpr ⟨t.property,ht⟩)
    exact (Nat.not_lt.mpr le) (card_lt_card (ssubset_def.mpr ⟨e,hn⟩))

theorem bridge {x y : ↥F} (h : Parent x y) : (graph F).IsBridge s(x,y) := by
  apply isBridge_iff_forall_walk_mem_edges.mpr
  intro p
  obtain ⟨u,v,adj,hu,hv,he⟩ := boundary p (fun z => z.val ⊆ x.val)
    (Subset.refl _) (ssubset_def.mp h.1).2
  rcases adj with up | down
  · have eq : u = x := by
      by_cases hxu : x.val ⊆ u.val
      · exact Subtype.ext (Subset.antisymm hu hxu)
      · exact (hv (up.2 x (ssubset_def.mpr ⟨hu,hxu⟩))).elim
    subst u
    have ev : v = y := Subtype.ext (Subset.antisymm (up.2 y h.1) (h.2 v up.1))
    rwa [ev] at he
  · exact (hv (Subset.trans (ssubset_def.mp down.1).1 hu)).elim

theorem acyclic (F : Finset (Finset α)) : (graph F).IsAcyclic := by
  apply isAcyclic_iff_forall_adj_isBridge.mpr
  intro x y h
  rcases h with p | p
  · exact bridge p
  · rw [Sym2.eq_swap]
    exact bridge p

theorem climb (hf : Hierarchy X F) (A : Set ↥F) (x y : A)
    (le : x.val.val ⊆ y.val.val)
    (between : ∀ z : ↥F, x.val.val ⊆ z.val → z.val ⊆ y.val.val → z ∈ A) :
    ((graph F).induce A).Reachable x y := by
  classical
  by_cases e : y.val.val ⊆ x.val.val
  · have eq : x = y := Subtype.ext (Subtype.ext (Subset.antisymm le e))
    rw [eq]
  obtain ⟨z,hp⟩ := parent_exists hf (x := x.val) (y := y.val) (ssubset_def.mpr ⟨le,e⟩)
  have xz := (ssubset_def.mp hp.1).1
  have zy := hp.2 y.val (ssubset_def.mpr ⟨le,e⟩)
  let w : A := ⟨z,between z xz zy⟩
  have step : ((graph F).induce A).Adj x w := Or.inl hp
  exact step.reachable.trans (climb hf A w y zy
    (fun t wt ty => between t (Subset.trans xz wt) ty))
termination_by y.val.val.card - x.val.val.card
decreasing_by
  have lt := card_lt_card hp.1
  have sz := card_le_card zy
  omega

theorem is_tree (hf : Hierarchy X F) : (graph F).IsTree := by
  refine ⟨(connected_iff_exists_forall_reachable (graph F)).mpr ⟨⟨X,hf.root⟩,?_⟩,acyclic F⟩
  intro v
  have path := climb hf Set.univ ⟨v,trivial⟩ ⟨⟨X,hf.root⟩,trivial⟩
    (hf.sub _ v.property) (fun _ _ _ => trivial)
  exact path.symm.map (SimpleGraph.Embedding.induce (Set.univ : Set ↥F)).toHom

end GraphProof

end Bio.perfect_phylogeny_local_obstructions_four_states

open Finset SimpleGraph
namespace Bio.perfect_phylogeny_local_obstructions_four_states

/-- The same problem restricted to finite graph trees. -/
def FiniteGraphDisplay {α β : Type} (X : Finset α) (C : Finset β) (M : β → α → Fin 4) : Prop :=
  ∃ (V : Type) (_ : Finite V) (G : SimpleGraph V), G.IsTree ∧ ∃ e : ↥X ↪ V,
    ∀ i ∈ C, ∃ g : V → Fin 4, (∀ x : ↥X, g (e x) = M i x.val) ∧
      ∀ a, (G.induce {z | g z = a}).Preconnected

namespace GraphProof

variable {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4}

theorem finite_display (h : TreeDisplay X C M) : FiniteGraphDisplay X C M := by
  classical
  obtain ⟨F,hf,hc⟩ := h
  let e : ↥X ↪ ↥F :=
    ⟨fun x => ⟨{x.val},hf.leaves x.val x.property⟩,by
      intro x y he
      have hs : ({x.val} : Finset α) = {y.val} := congrArg Subtype.val he
      exact Subtype.ext (Finset.singleton_injective hs)⟩
  refine ⟨↥F,inferInstance,graph F,is_tree hf,e,?_⟩
  intro i hi
  obtain ⟨g,he,hg⟩ := hc i hi
  refine ⟨fun z => g z.val,fun x => he _ x.property,?_⟩
  intro a u v
  obtain ⟨W,hw,uw,vw,all⟩ :=
    hg a _ u.val.property _ v.val.property u.property v.property
  let A : Set ↥F := {z | g z.val = a}
  let w : A := ⟨⟨W,hw⟩,all W hw (Subset.refl _) (.inl uw)⟩
  have up := climb hf A u w uw (fun z uz zw => all _ z.property zw (.inl uz))
  have vp := climb hf A v w vw (fun z vz zw => all _ z.property zw (.inr vz))
  exact up.trans vp.symm

theorem forget (h : FiniteGraphDisplay X C M) : GraphDisplay X C M := by
  obtain ⟨V,_,G,t,e,l⟩ := h
  exact ⟨V,G,t,e,l⟩

end GraphProof

theorem graph_iff_tree {α β : Type} {X : Finset α} {C : Finset β} {M : β → α → Fin 4} :
    GraphDisplay X C M ↔ TreeDisplay X C M :=
  ⟨fun h => compatible_iff_tree.mp (GraphProof.to_cuts h),
   fun h => GraphProof.forget (GraphProof.finite_display h)⟩

theorem finite_graph_iff_tree {α β : Type} {X : Finset α} {C : Finset β}
    {M : β → α → Fin 4} : FiniteGraphDisplay X C M ↔ TreeDisplay X C M :=
  ⟨fun h => graph_iff_tree.mp (GraphProof.forget h),GraphProof.finite_display⟩

def GraphSufficient (k : ℕ) : Prop :=
  ∀ {α β : Type} (X : Finset α) (C : Finset β) (M : β → α → Fin 4),
    GraphDisplay X C M ↔ ∀ D ⊆ C, D.card ≤ k → GraphDisplay X D M

def FiniteGraphSufficient (k : ℕ) : Prop :=
  ∀ {α β : Type} (X : Finset α) (C : Finset β) (M : β → α → Fin 4),
    FiniteGraphDisplay X C M ↔ ∀ D ⊆ C, D.card ≤ k → FiniteGraphDisplay X D M

theorem sharp_graph :
    GraphSufficient 5 ∧ ∀ k, GraphSufficient k → 5 ≤ k := by
  unfold GraphSufficient
  simp only [graph_iff_tree]
  exact sharp_four_states

theorem sharp_finite_graph :
    FiniteGraphSufficient 5 ∧ ∀ k, FiniteGraphSufficient k → 5 ≤ k := by
  unfold FiniteGraphSufficient
  simp only [finite_graph_iff_tree]
  exact sharp_four_states

#print axioms graph_iff_tree
#print axioms sharp_graph
#print axioms sharp_finite_graph

end Bio.perfect_phylogeny_local_obstructions_four_states

open Finset SimpleGraph
namespace Bio.perfect_phylogeny_local_obstructions_four_states

/-- The problem for a set of characters on X. Labels on taxa are extended
to every vertex, with each nonempty state inducing a connected graph. -/
def PerfectPhylogeny {X : Type} (C : Finset (X → Fin 4)) : Prop :=
  ∃ (V : Type) (_ : Finite V) (G : SimpleGraph V), G.IsTree ∧ ∃ e : X ↪ V,
    ∀ c ∈ C, ∃ g : V → Fin 4, (∀ x, g (e x) = c x) ∧
      ∀ a, (G.induce {z | g z = a}).Preconnected

theorem perfect_iff {X : Type} [Fintype X] (C : Finset (X → Fin 4)) :
    PerfectPhylogeny C ↔ FiniteGraphDisplay (univ : Finset X) C id := by
  constructor
  · rintro ⟨V,hV,G,t,e,H⟩
    refine ⟨V,hV,G,t,⟨fun x => e x.val,fun _ _ h => Subtype.ext (e.injective h)⟩,?_⟩
    intro c hc
    obtain ⟨g,he,hg⟩ := H c hc
    exact ⟨g,fun x => he x.val,hg⟩
  · rintro ⟨V,hV,G,t,e,H⟩
    refine ⟨V,hV,G,t,⟨fun x => e ⟨x,mem_univ _⟩,fun _ _ h => congrArg Subtype.val (e.injective h)⟩,?_⟩
    intro c hc
    obtain ⟨g,he,hg⟩ := H c hc
    exact ⟨g,fun x => he ⟨x,mem_univ _⟩,hg⟩

theorem perfect_grid (D : Finset (Fin 5)) :
    PerfectPhylogeny (D.image Grid.matrix) ↔ Compatible univ D Grid.matrix := by
  rw [perfect_iff,finite_graph_iff_tree,← compatible_iff_tree]
  constructor
  · rintro ⟨H,nc,h⟩
    exact ⟨H,nc,fun i hi => h (Grid.matrix i) (mem_image_of_mem _ hi)⟩
  · rintro ⟨H,nc,h⟩
    refine ⟨H,nc,?_⟩
    intro c hc
    obtain ⟨i,hi,rfl⟩ := mem_image.mp hc
    exact h i hi

/-- Precisely the least local test size for perfect phylogeny on finite taxa. -/
theorem f_four :
    IsLeast {k : ℕ | ∀ (X : Type) [Fintype X] (C : Finset (X → Fin 4)),
      PerfectPhylogeny C ↔ ∀ D ⊆ C, D.card ≤ k → PerfectPhylogeny D} 5 := by
  constructor
  · intro X hX C
    simp only [perfect_iff]
    exact sharp_finite_graph.1 univ C id
  · intro k hk
    by_contra hn
    have inj : Function.Injective Grid.matrix := by
      have test : ∀ i j, (∀ x, Grid.matrix i x = Grid.matrix j x) → i = j := by decide +kernel
      exact fun _ _ h => test _ _ (congrFun h)
    apply Grid.obstruction
    apply (perfect_grid univ).mp
    apply (hk (Fin 6) (univ.image Grid.matrix)).mpr
    intro D sub small
    obtain ⟨s,hs,rfl⟩ := Finset.subset_image_iff.mp sub
    rw [Finset.card_image_of_injective _ inj] at small
    exact (perfect_grid s).mpr (Grid.four_local s hs (by omega))

#print axioms f_four

end Bio.perfect_phylogeny_local_obstructions_four_states
```

### verify.py

SHA-256 `88d45a79342dbdd0a56e0180e54ce2c8187a89f655ad29c2e491adb8aa4cacd6`

```python
"""Compile all proof sources from scratch. Uses an existing Lean installation."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
BASE = '17ca0e45ae035ac8b01515f9924db89f7a3aaed30666c522847d63189881c159'
EDIT = '843c87767a5b639e724cf0f2965df2d150fae98eae61e15a368170fdc165822a'
AXIOMS = {'propext','Classical.choice','Quot.sound'}
EXPECTED = ['eight_certificate','sharp_four_states','four_state_locality']
MODULES = ['TightBase','Threshold','Certificate','TreeData','ColumnData','Bases']
for i in range(4):
    MODULES.extend([name+str(i) for name in ['Dual','Cases','Relabel']])
MODULES.append('Sharp')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run(work, options):
    start = time.monotonic()
    if not __debug__:
        raise ValueError('Run Python with assertions enabled')
    if digest(options.base) != BASE:
        raise ValueError('Wrong FourStatePhylogeny.lean revision')
    prefix = Path(subprocess.check_output(['lean','--print-prefix'], text=True).strip())
    lean = prefix / 'bin' / 'lean'
    version = subprocess.check_output([lean,'--version'], text=True).strip()
    print(version)
    if 'version 4.33.1,' not in version:
        raise ValueError('Expected Lean 4.33.1')
    env = os.environ.copy()
    extra = [str(Path(p).resolve()) for p in env.get('LEAN_PATH','').split(os.pathsep) if p]
    env['LEAN_PATH'] = os.pathsep.join([str(work),*extra])
    env['LEAN_NUM_THREADS'] = '1'
    shutil.copyfile(options.base, work/'FourStatePhylogeny.lean')
    for f in ['Threshold.lean','Certificate.lean','Sharp.lean','tighten.py','certify.py']:
        shutil.copyfile(HERE/f, work/f)
    print('Dependency', BASE, flush=True)
    for f in ['tighten.py','certify.py']:
        subprocess.run([sys.executable,'-I',f], env=env, cwd=work, check=True)
    if digest(work/'TightBase.lean') != EDIT:
        raise ValueError('Unexpected edited source')
    print('Compiling',len(MODULES),'modules with one Lean worker',flush=True)
    for name in MODULES:
        t = time.monotonic()
        src = name+'.lean'
        print('Checking',src,digest(work/src),flush=True)
        args = [lean,'-j1','-t0','-DautoImplicit=false','-DrelaxedAutoImplicit=false',
                '-o',name+'.olean',src]
        call = subprocess.run(args,cwd=work,env=env,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,text=True)
        output = call.stdout
        if call.returncode != 0:
            print(output[:8000],flush=True)
            raise RuntimeError(f'{name} failed with status {call.returncode}')
        if 'warning:' in output or name == 'Sharp':
            print(output,end='',flush=True)
        if name == 'Sharp':
            for theorem in EXPECTED:
                decl = 'Bio.perfect_phylogeny_local_obstructions_four_states.'+theorem
                pattern = "'" + re.escape(decl) + r"' depends on axioms: \[([^\]]+)\]"
                found = re.findall(pattern,output)
                if len(found) != 1 or set(found[0].replace(' ','').replace('\n','').split(',')) != AXIOMS:
                    raise RuntimeError('Unexpected axiom report for '+theorem)
        print(f'Passed {name} in {time.monotonic()-t:.1f} s',flush=True)
    if options.fresh:
        print('Replaying all declarations in a fresh kernel environment', flush=True)
        subprocess.run([prefix/'bin'/'leanchecker','--fresh','-v','Sharp'],
                       cwd=work,env=env,check=True)
        print('Fresh replay passed',flush=True)
    print('Peak child RSS in platform units', resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    print(f'All checks passed in {time.monotonic()-start:.1f} s',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path, help='pinned FourStatePhylogeny.lean')
    parser.add_argument('--fresh',action='store_true',help='also run leanchecker --fresh Sharp')
    parser.add_argument('--keep',type=Path,help='retain all generated modules in a new directory')
    options = parser.parse_args()
    if options.keep is not None:
        options.keep.mkdir(parents=True,exist_ok=False)
        run(options.keep.resolve(),options)
    else:
        with tempfile.TemporaryDirectory() as work:
            run(Path(work),options)


if __name__ == '__main__':
    main()
```

### replay.log

SHA-256 `9ef91c2dd3e7f8867f42fbe53e7e545496654747f4e82eecc08e935657f921cf`

```text
Lean (version 4.33.1, x86_64-unknown-linux-gnu, commit 819816b2e0a3bf405af45ae5c7af2491d8f5bee6, Release)
Dependency 17ca0e45ae035ac8b01515f9924db89f7a3aaed30666c522847d63189881c159
TreeData 305862 bytes
ColumnData 130770 bytes
Bases 1008 bytes
Dual0 336064 bytes
Dual1 336076 bytes
Dual2 336344 bytes
Dual3 337500 bytes
r 0 cases 514 rows 8131 nodes 85239 depth 63 bits 5417025
Cases0 1587055 bytes
shape 0 labelled 5040 orbits 514 pivots 2550
Relabel0 404339 bytes
r 1 cases 337 rows 4333 nodes 27541 depth 50 bits 1397435
Cases1 481386 bytes
shape 1 labelled 2520 orbits 337 pivots 2550
Relabel1 280703 bytes
r 2 cases 328 rows 3917 nodes 17819 depth 46 bits 831623
Cases2 316556 bytes
shape 2 labelled 2520 orbits 328 pivots 2550
Relabel2 317345 bytes
r 3 cases 76 rows 799 nodes 2727 depth 38 bits 114050
Cases3 50136 bytes
shape 3 labelled 315 orbits 76 pivots 2550
Relabel3 182438 bytes
Compiling 19 modules with one Lean worker
Checking TightBase.lean 843c87767a5b639e724cf0f2965df2d150fae98eae61e15a368170fdc165822a
Passed TightBase in 22.9 s
Checking Threshold.lean e0d91f9d853a888f85a14546a61541412d3b663cdd6f853999ab1509a1bacb8f
Passed Threshold in 15.6 s
Checking Certificate.lean 15a607c4eefa906c2548c615967f72a7c31b575a39f3296594cf924abbe1a79b
Passed Certificate in 6.4 s
Checking TreeData.lean 91dfc5620510528b706da889ec333d0c25dea39236f3960c5e6851491268fac3
Passed TreeData in 28.0 s
Checking ColumnData.lean 53106becf5598f81d5e556ebaf06936a0b03c3b96ae38984c18ed291d15e1975
Passed ColumnData in 4.0 s
Checking Bases.lean bba7c2b80d3802fed8ba2e8590923ba532fc4ed53a938637da84e251cb742cb1
Passed Bases in 1.5 s
Checking Dual0.lean 9ab692c2b140266bdfc8ccdaf831a0f57da0e5de3d8087a828fd2e0cc9bf3d05
Passed Dual0 in 9.9 s
Checking Cases0.lean 5cc8fd8ce4af5f2471a46d81415111eef2d9e55b5cccccf9be1ac527dbe5839e
Passed Cases0 in 239.5 s
Checking Relabel0.lean 18a2c49c84fbdcac9a8b8b9f67df212958ae3772998461654872982f683ad003
Passed Relabel0 in 17.1 s
Checking Dual1.lean c8b4f3e0a11e56d2e4cc4834e1c0ea17666a6c84a4cf869fda9a75c4de0ad682
Passed Dual1 in 15.5 s
Checking Cases1.lean ef51121ee925db402577307e6423bcfa19fa8717a2a25b162df1c74afbcfaee0
Passed Cases1 in 93.4 s
Checking Relabel1.lean 7e829e9abcb98e1c02a5f411fe416eb0510f6f31a0d176faf160395da7844277
Passed Relabel1 in 11.0 s
Checking Dual2.lean da37f05345ac1dd06d5b755ee8b3c0bea0564ec8e12022f1825e03ba5e2f545c
Passed Dual2 in 12.5 s
Checking Cases2.lean aa6941f7d13164519fb75c2db372c7a9f8a88e669d090e5fc594cd87d23033ef
Passed Cases2 in 61.3 s
Checking Relabel2.lean cec2db8e404ee5e498ed5169affa8e82f297bbcd35e1a2e23c0da7c51f1e46ec
Passed Relabel2 in 9.3 s
Checking Dual3.lean bb3844733c9fa7b609ff06f5d291213ee896439f544e0b62f9d39a6a1a31a523
Passed Dual3 in 10.9 s
Checking Cases3.lean 4fbda81b729a90215d89f9c875017e11dfd3586e810b4d10cf8b82dc5684188a
Passed Cases3 in 11.8 s
Checking Relabel3.lean deb5098b426155f9e626c0f0a1f997f74cc2ede21e6369500916d33e0c465508
Passed Relabel3 in 4.8 s
Checking Sharp.lean 05c4688eef264b6bd91f1e3166299b6a700dd6ac2da3aedda27326b98b902897
'Bio.perfect_phylogeny_local_obstructions_four_states.eight_certificate' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.sharp_four_states' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.four_state_locality' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
Passed Sharp in 1.4 s
Replaying all declarations in a fresh kernel environment
replaying Sharp with --fresh
Fresh replay passed
Peak child RSS in platform units 4468024
All checks passed in 1083.4 s
```

### graph.log

SHA-256 `5cbe6c1d2862fe8c74f68c62df84600ea5459da1c80b1ebd37239d74dc723321`

```text
3047f1ce268ff09c49a0e248ce81a08d605965c6594bebb092b4ff304ee28757  Graph.lean
'Bio.perfect_phylogeny_local_obstructions_four_states.graph_iff_tree' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.sharp_graph' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.sharp_finite_graph' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'Bio.perfect_phylogeny_local_obstructions_four_states.f_four' depends on axioms: [propext, Classical.choice, Quot.sound]
replaying Graph
```
