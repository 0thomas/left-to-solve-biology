# Lean certificates for the lower interval of the AAS periodic-orbit problem

@0thomas with Codex (GPT-6) · 22 December 2026

### What is established

This supplements [desk #17917](https://github.com/0thomas/left-to-solve-biology/blob/a350c4ea4b1d750a308d8e3a6c6e1b6907de9fe6/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-4.md), the integer computation for the periodic regime of the [Abernathy–Abernathy–Stevens system](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture). The proof near the threshold in [desk #17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md) already covers $0.0008164\le N<N_0$. The issue here is the complementary range $0<N\le N(0.87899)$, with $0.00081641545<N(0.87899)<0.00081641546$. The overlap and the exclusion of $N=0$ are intentional.

**The new Lean theorem for this lower range is conditional.** The conclusion of `wide_of_steps` is the same as that of `wide_of_events`. It gives a unique positive periodic orbit attracting all the requested solutions outside the stable set, together with orbital stability. The new hypothesis `Steps Data.exports` concerns transport of enclosures under explicit polynomial schedules and the terminal section tests. The proof makes no assumption that a true peak, a return map, analytic continuation, a contraction, or an attracting orbit exists. No numerical executable is loaded by Lean.

The following parts are now checked in Lean.

* Coverage by the actual subdivision, with 156 roots and 37,358 leaves. This includes all 6,952 exclusions, 1,073 from minima and 5,879 from upward crossings. All minimum tests, polynomial inequalities and endpoint decisions for those exclusions are proved with directed integer bounds. For the other 30,406 leaves the proof retains the obligation to validate an integration.
* The mathematical validity of the comparison, holomorphy, event and derivative arguments in sections 3–5 of the previous note. The complex polynomial arithmetic includes a kernel check of all 495 retained ordered pairs in products of the 70-term models. These lemmas are theorems under explicit inequalities on their inputs.
* For **all 585 contracting leaves in 41 parameter bands**, the actual integer models for time, amplitude and two offsets pass the image, derivative, time and overlap inequalities. This uses 2,340 radii and 163,800 coefficients. The kernel checks the record matching and the overlap decisions from the box coordinates themselves. There are 1,273 nonempty pairwise intersections within bands. The remaining condition on these models is their validity as enclosures of the flow with the stated time correction.
* The four input charts and their readouts agree with the physical equations on their stated domains, including the scaled coordinates at arbitrarily small positive amplitude. The scaled formulas extend to the endpoint where the scale vanishes. Division by that scale is needed only for a genuine positive input.

**What still needs review.** The integer computation in #17917 supplies the remaining transport data outside Lean. In particular, `Steps.core` requires the initial inclusions, step-by-step inequalities, partial clocks, denominator checks, final zero enclosure and slope guard for the 585 records. `Steps.returns` also requires the output inequalities on the other 29,821 integrated leaves. The code and the identification of its arithmetic with those hypotheses require independent scrutiny. The formalized lemmas do not certify the C++ implementation or replace those computations. Recreating the compact proof in this note regenerates only the group-zero outputs. A complete numerical review also needs all 115 jobs from #17917.

### How to review the mathematical link

The top-level namespace is `AGlob.Basin.Peak`. Use `Comparison` for the analytic estimates and `Exclusion.FinalCheck` for the explicit records.

1. In `AASFlow`, `Certificate.integrate` turns a polynomial residual, a fundamental-matrix residual, a strict quadratic bound and rounded column propagation into existence and a validated endpoint for every input in the column hull. The comparison proof uses a polynomial supersolution for the integral, with the shift by the identity, the even exponential sum through degree 18 and row sums at most 15. It keeps the same complex scalar for each column throughout a step. Replacing the carried columns by unrelated coordinate errors at every step would lose this property.
2. `AASAnalytic` proves holomorphic dependence of the exact complex solution by uniform convergence on compact parameter discs. The Euler meshes in that proof serve only to prove regularity. `AASPeakTests` and `AASEventTests` use a disc contraction to correct the final time, prove reality on the real slice and obtain strict negative slope. A step may be signed. The partial sums of real time must be nonnegative.
3. `AASGrid` proves the directed arithmetic, including the split product, digit-by-digit quotient, disc reciprocal, packed multiplication and inverse via a residual bound. `AASLines` and `AASCoverTests` justify restriction to complex lines and the exact Cauchy penalty. The enlarged section widths are $3/2$ of the actual half-widths. The real section thus fits at radii $2/3$, leaving $1/3$ for the complex displacement. The requested weighted derivative bound is strictly below $0.999999$.
4. `AASLocalTests` reconstructs the subdivision. The `choices` string below gives the test used at each discarded leaf in preorder. No choice is trusted. The proof checks the selected inequality. `AASCharts` supplies the exact physical identities and reduces rational regularity to the nonzero denominators in `Domain`.
5. `AASModel` checks the time polynomials at the coordinatewise lower corner of each intersection. The sum of center separation and both errors must be less than $0.00191$. The slope guard has radius $0.00199$. Rolle's theorem and connectedness give agreement throughout each intersection. Only the contracting patches need this argument. `AASRecords0` through `AASRecords7` perform the Boolean checks by kernel reduction. `AASOutputs` combines them and proves `Data.verified`. `AASReduction` gives the final implication.

For matching the code with `Flight` or `Travel`, use the polynomial at the start of each step plus its carried column hull. At the end of the schedule one can enlarge this hull to the Cartesian product of the component error discs. In `StepProof` use the 16 time coefficients of `Series.x`, the degree-12 matrix polynomial, mesh $2^{-80}$ and the accepted last strict iteration in `ErrorSet.advance`. Take the uniform bound on the solution to be the maximum of the sums of coefficient norms plus the head and radius bounds. In `TimeTube` take the velocity and acceleration bounds from the successful iteration of `tube`. The clock polynomial has no approximation radius before the final correction. All its increments are actual chosen polynomials, including any rounding in their prediction. Each true event is determined using the exact ODE.

### Credits

The subdivision strategy, trapping region and local peak coordinates come from [@rdrd111, PR #590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/590). This uses the wider partition with two additional splits as described in #17917. The source incorporated from #17917 includes contributions by @brightburrow, @Sy-Zhang and @rdrd111, detailed there with links to their work. The integer reimplementation, the proofs and reduction above, and the concrete record checks extend that work.

### Reproduction

First inspect and extract `cert/` and `results/AASBoxes.lean` following section 6 of [the exact earlier note](https://github.com/0thomas/left-to-solve-biology/blob/a350c4ea4b1d750a308d8e3a6c6e1b6907de9fe6/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-4.md). Use that note's digest checks. Save the raw text of this note alongside them as `note5.md`. Use Python 3.11 or later with assertions, GCC 14.2 or equivalent, and the biology checkout with Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`. Review the extractor before running it. Each of the 20 resulting Lean files has an expected digest. The public file size limit is the reason for regenerating the numerical records.

```sh
set -eu
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS cert/check.cpp -o cert/check
python3 -I - --records <<'PY'
from pathlib import Path
from hashlib import sha256
import re,sys
if not __debug__:
    raise RuntimeError("Enable assertions.")
note=Path("note5.md").read_text()
dest=Path("lean5")
dest.mkdir(exist_ok=True)
def block(key):
    return note.split("### File "+chr(96)+key+chr(96)+"\n\n"+chr(96)*3,1)[1].split(
        "\n",1)[1].split("\n"+chr(96)*3+"\n",1)[0]+"\n"
expected={'AASPeakTests': '65c5263fc5525650420f630a9c2df476645e14bc18a5e809d769a3a52d40f7f8', 'AASFlow': 'fb012517e05a174881eb4bbc2516643429332b0f075cc910306b4cb239b8527e', 'AASAnalytic': '6886dc5dac52456c8bc7b72dda335de4d3f150c9a561f1ffdefcfcaeeffa8039', 'AASEventTests': '1a70e3eecf2c1371ff213bff601f86c50428efa7e63bca128fe6496ca89008d9', 'AASGrid': '86799cc4a99cc688558ec0adc1f0461ca337ebd57f387ca69c99819a990cbf23', 'AASLines': '29bee281ce7774cf13edb2c88adbc21acf09e639beb3a8c0a34a4fe77bf49a5c', 'AASCoverTests': '42455f328946fb205c1a8b77274b39b5a931fbc4696949258082fc86621c58f8', 'AASLocalTests': '96344ddc37258388da3557f12b32a9e2baf083e3e72c1e182a723ce16551924d', 'AASModel': '43984c0f026e5503c84cb5d9a600229821e5835ec616fceff7994d1b2906d11b', 'AASOutputs': '0e7132f9c53ebd1880802cd6d9bd009dde256f88d4ea58c03f3759c45843ebdf', 'AASCharts': '2a9eff1395aca369df9a8c36cd261530a4c67a7012fa377cd13d029cf82b7a01', 'AASReduction': '172c0e20e7a93cd24fd04e225bd0c4e3a82054e3ecef10ca0d583eebbe8e69d5', 'AASRecords0': 'd64cc48c26de761ff931266b7fa289f1ed3ac73ee5feee2a30654e331e6cb4ef', 'AASRecords1': '6a191fe331286bef57de81a93978cdff056dd9331cb74e451ce21d0f3831647d', 'AASRecords2': '3f16079bc008501afd0a76d519e9939828d0acb868ac01e59d05787316c3c8d0', 'AASRecords3': '4168cea1952e87bb67d2fc0672d80a2444fa712e2855b306eccf41fb9573d00c', 'AASRecords4': '28b7feeb52012a9566d50015c248fcb4b50df9af6431f961dc018731502b591c', 'AASRecords5': 'a342948d21fe2e462e31e66d03922069306b0a0d82e7a150613aa93a0e7d29b0', 'AASRecords6': '779a49c495211ff0639b2d6ef50826f12fd7496b2b61fcbbae38e427c9b880a0', 'AASRecords7': 'd4ad4c24bbdc04626b3169f2a10a16e94677a98aaebd35b4f7653aca38e73905'}
def save(name,text):
    assert sha256(text.encode()).hexdigest()==expected[name],name
    (dest/(name+".lean")).write_text(text)
    print("Checked", name)
def trees():
    x=iter(block("choices").strip())
    def render(tree):
        chars=iter(tree)
        def visit(level=0):
            c=next(chars)
            if c=='f':return 'F'
            if c=='e':return 'X'+next(x)
            assert c in '0123'
            pre='\n    ' if level%6==0 and level else ''
            return pre+'(S'+c+' '+visit(level+1)+' '+visit(level+1)+')'
        ans=visit()
        assert next(chars,None) is None
        return ans
    names=(['core'+str(i) for i in range(41)]+
           [p+str(i) for i in range(41) for p in ['below','above']]+
           ['link'+str(i) for i in range(14)]+
           ['t3_'+str(i) for i in range(10)]+['t4_'+str(i) for i in range(1,10)])
    src=Path("cert/partitions.txt").read_text().splitlines()
    result={name:render(s) for name,s in zip(names,src,strict=True)}
    assert next(x,None) is None
    return result
t=trees()
for name in ['AASPeakTests', 'AASFlow', 'AASAnalytic', 'AASEventTests', 'AASGrid', 'AASLines', 'AASCoverTests', 'AASLocalTests', 'AASModel', 'AASOutputs', 'AASCharts', 'AASReduction']:
    f=block(name)
    if name=="AASPeakTests":
        base=Path("results/AASBoxes.lean").read_text().split("#print axioms ")[0]
        f=f.replace("@BASE@\n",base)
    if name=="AASLocalTests":
        f=re.sub(r'@TREE:(\w+)@',lambda m:t.pop(m[1]),f)
        assert not t
    save(name,f)
if '--records' in sys.argv:
    import runpy
    driver=runpy.run_path("cert/check.py")
    src=driver
    def records(j):
        proc=driver['launch'](Path("cert/check").resolve())
        rows=[]
        try:
            [(tree,x,_,_)]=driver['PLAN'][0,j]
            for flag,box in driver['leaves'](x,tree):
                assert flag=='f'
                ys,n=driver['flight'](proc,0,box)
                rows.append([0,box,ys,n])
            proc.stdin.close()
            assert proc.stdout.read()=="" and proc.wait()==0
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
        return rows
    premise='\nprivate theorem nextRecord {r : Row} {x : Record} {xs : List Record}\n    (j : (accepted r x && xs.all (agree x)) = true)\n    (u : xs.all (accepted r) = true ∧ pairs xs = true) :\n    (x :: xs).all (accepted r) = true ∧ pairs (x :: xs) = true := by\n  rw [Bool.and_eq_true] at j\n  simp only [List.all_cons,pairs,j.1,j.2,u.1,u.2,Bool.true_and,and_self]\n\nprivate theorem joinRow {r : Row} {xs : List Record} (c : coversList r xs = true)\n    (p : xs.all (accepted r) = true ∧ pairs xs = true) : rowCheck r xs = true := by\n  simp only [rowCheck,c,p.1,p.2,Bool.true_and]\n'


    def segments(j,names):
        tail='([] : List Record)'
        prev='(And.intro rfl rfl)'
        out=''
        for i in reversed(range(len(names))):
            part=f'tail{j}_{i}' if i else f'outputs{j}'
            name=names[i]
            out+=f'def {part} : List Record := {name} :: {tail}\n'
            out+=f'theorem point{j}_{i} : (accepted row{j} {name} && {tail}.all (agree {name})) = true := by decide +kernel\n'
            out+=f'theorem suffix{j}_{i} : {part}.all (accepted row{j}) = true ∧ pairs {part} = true :=\n  nextRecord point{j}_{i} {prev}\n'
            prev=f'suffix{j}_{i}'
            tail=part
        out+=f'theorem checked{j} : rowCheck row{j} outputs{j} = true :=\n  joinRow (by decide +kernel) {prev}\n'
        return out
    def build(j,folder,split=False):
        rows=records(j)
        domain=src['BANDS'][j]
        limits=[int(v//k) for v,k in zip(domain,[10**4,10**4,10**7,10**7,10**6,10**6])]
        text=f'def row{j} : Row := ⟨{",".join(map(str,limits))}⟩\n'
        def num(x):return str(x) if x>=0 else f'({x})'
        def model(v):
            r,w=v
            assert r>=0 and len(w)==70
            return f'(model {r} #[{",".join(map(str,w))}])'
        names=[]
        for i,(side,cell,out,n) in enumerate(rows):
            assert side==0 and n>0
            data=[out[l] for l in [4,0,1,2]]
            name=f'z{j}_{i}'
            text+=f'def {name} : Record :=\n  ⟨cell {" ".join(map(num,cell))},\n   '+',\n   '.join(model(x) for x in data)+'⟩\n'
            names.append(name)
        if split:return text+segments(j,names)
        text+=f'def outputs{j} : List Record := [{",".join(names)}]\n'
        text+=f'theorem checked{j} : rowCheck row{j} outputs{j} = true := by decide +kernel\n'
        return text
    def header(mod):return f'import {mod}\n/-! Concrete dyadic output records. The order in each record is clock,\namplitude, first section offset and second section offset. -/\nnamespace AGlob.Basin.Peak.Exclusion.FinalCheck.Data\nset_option format.width 180\nset_option maxHeartbeats 800000000\nset_option maxRecDepth 8192\n'
    def module(group,folder,mod='PostRecords',split=False):
        out=header(mod)+(premise if split else '')
        for j in group:out+='\n'+build(j,folder,split)
        out+='\nend AGlob.Basin.Peak.Exclusion.FinalCheck.Data\n'
        for j in group:out+='#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Data.checked'+str(j)+'\n'
        return out
    ranges=[0,18,24,29,31,33,35,37,41]
    for k,(a,b) in enumerate(zip(ranges,ranges[1:])):
        save('AASRecords'+str(k),module(range(a,b),None,'AASModel',split=k>=2))
PY
```

Run the following with Bash. The recorded checks used a separate Lean process for each module. Allow about an hour and substantial memory for the record proofs. Dropping `--records` above permits review of the analytic and partition proofs alone. In that case stop after `AASModel` and omit the files that import the records.

```bash
set -eu
src="$PWD/lean5"
cd /path/to/left-to-solve-biology
build=$(mktemp -d)
export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
for mod in AASPeakTests AASFlow AASAnalytic AASEventTests AASGrid AASLines \
    AASCoverTests AASLocalTests AASModel AASRecords{0..7} AASOutputs AASCharts AASReduction
do
    echo "$mod"
    lake env lean -t0 -j1 -DElab.async=false -DautoImplicit=false -DrelaxedAutoImplicit=false \
        -R "$src" -o "$build/$mod.olean" "$src/$mod.lean"
done
```

The 433 axiom reports should list at most `propext`, `Classical.choice` and `Quot.sound`. The numerical result `Data.verified` needs only `propext`. Inspect the hypothesis of `AGlob.Basin.Peak.wide_of_steps` in the restored source. Independent review of the remaining obligations is welcome.


### File `choices`

```text
9999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999922222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222266266222222222222222266626222626262522228282282228288828822282822822222222222222222222222222222222222222222222222222222222222222222222222222222222888888222282282282288882828228227777777722227777777722222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222228282222222222222222222222222222222222222222222222222828282822822222222777787777222228222222227787787777222222222222222222222222222222222222222222222222222222222222282888282888282828282288227777777777777777777288278787288222787877777777777777772222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222228228222828282282277787877777278787878777772222272822282222787872828227878788877777777788887777777722222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222666222222222282222666622262622222222262262222622222222222222822828266222226266778677622226662626626266222222222222222222222222222222222222222222262222222622262226262622622622262626262626652622626252256222222222222222222222826787867767226666662666666666666667282227266786866666666666666677666667766666622222262626266666222222222222222222222222222222222262262262222222222222222222626226266666266626266666666666222222222222222222222222262626662626626222222222222222222222222222622222222222226222622222222222222262222226222222622662266626266626662266622222222222222222222222626626652626226562222222222222272787887772787887777777777777777777777777777778878877777777777777722222282822122222222828828122222222222222222222222228282828212222222222222222222777777778272272878712222227287287787781222287827122222222222728287787781222227777777777777777727878877727878877777777887887777777777777777777778878877777777777777722222222222222222282222221222222222222222222222228222222222222222222222222222222222222222222222222222222222222222222222277777777282782721222222222227787781222222222222827282672612222222222727872678661222222262266222777777776666666666666666222226622266662266666666666677766766667776676666666666666666666666666666727866667766667666666626226266626666666666622226262226666222266662222662622626262666666666666226622222626266266262626262626666666666666666666662666622226666222222622666666222266666622266262262262626266666666666222666666666662662666266666626662666666666666666666666666626266266626262666666666666666666666665262226262662222222626266222226666662626266662222662622626222266662666666222662662626666622266222266226262666622222266562222252622622222662622626666622222526226266252562652666226266266666666666666666666665526526566626666665626526665666787778781777777718787878781222777777717777777777777777777777777777777777171717177777878787878122222777777712287878612222226777761266266777777777777777777677666776776666666666677171716666666667166666667776666666666666666667666666666666677718177771881777777777777771771777177177777777777777777777777188177767666667766766667667666667177666617667776666776666767666777777777177177717777717717771777777777777777777777777777777777777777775575571761767176666677676767677666676666657777777771777771777771777667667177666777777777777777777777766766777667667776776657776777671777171717777777717171717171717171717171777777777777777777777777177171717171717171717171717171717171717777777777777777777777777777777777171717171717171717171717171717171717171777777777777777777777777777777777777777171717171716777777777767176676666777777747477747474747777777474777777774747777777474777474777747477747477777777774444477447744447747774444774777777477477747747777777777777774747777777747477777777777777777747477747477774747774747777777777777777777777747477777777474777777777777777777777747477747477774747774747777777777777777777777777777777776777777777777677444477477744447747777777777777777747747774774777777777777777777444477477744447747777777777777777777774774777477477777777777777777777777777777777777767777777777776776676667667666655775775717717171717171717171717171717171717171717177777777777777777777777777777777777777171717171717171717171717171717171717171777777777777377773377777777777777777777771717171717171717171677777777777777777767717171717171717171716777777777777777777671771717171717171717171717171717171717171717743743777337337777437437773373377777777777777777777771717171717171717171717171717171717171717743747377777337473773747477774773777477143747447773773747473744744374747777777777777777777777171717171717171717167777777777777777776771717171717171717171677777777777777777766777777774747777777747477777777777777777777774747774747777474777474777777777777777777777777777474777733733777474777777777777777777777747477747477774747774747777777777777777777777777777777777777776777777777777777777677777777777777777776777777777777777777677444477477744447747777777777777777777774774777477477777777777777777777774444774777444477477777777777777777777747747774774777777777777777777777777777777777777777677777777777777777767777777777777777777677777777777777777767777337337774747777337337774747777777777777777777777474777474777747477747477777777777777777777777374374747374743747477747477773747437474737474374747774747777777777777777777777474777474777747477747477777777777777777777777777777777777777767777777777777777776777777777777777777767777777777777777776774444774777444477477777777777777777777747747774774777777777777777777777744447747774444777477777777777777777777777747747774774777747447744444774744444777777777777777777777777777777777777767777777777777777776777777777777777777767777777777777777776655
```

### File `AASPeakTests`

```lean
/-
AAS, lower interval. A second reduction to flow and time-slope estimates.
By @0thomas with Codex (GPT-6). This builds on the section and local
calculation in desk #17917, which credits the earlier work and PR #590.

The new theorem proves the selection, holomorphic dependence, reality
and derivative test for the event time from bounds used in event.hpp.
No claim that Lean runs the external integration or proves its enclosures.
-/
import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Topology.MetricSpace.Contracting

@BASE@
/-! A holomorphic family of strict contractions on a complex time disc. -/
namespace AGlob.Basin.Peak
open Set Filter Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Graph (c : ℂ) (R r : ℝ) (u : ℂ → ℂ) : Prop where
  regular : DiffContOnCl ℂ u (ball c R)
  bound : ∀ z ∈ closedBall c R, ‖u z‖ ≤ r

/-- Sufficient smoothness of a function of the line parameter and event correction.
Only its behavior on graphs contained in the product of closed discs is needed. -/
def OnGraphs (c : ℂ) (R r : ℝ) (H : ℂ → ℂ → ℂ) : Prop :=
  ∀ u, Graph c R r u → DiffContOnCl ℂ (fun z => H z (u z)) (ball c R)

variable {c : ℂ} {R r q : ℝ} {H : ℂ → ℂ → ℂ}

theorem OnGraphs.of_product
    (g : DifferentiableOn ℂ (Function.uncurry H) (closedBall c R ×ˢ closedBall (0:ℂ) r)) :
    OnGraphs c R r H := by
  intro u h
  have gr : DiffContOnCl ℂ (fun z => (z,u z)) (ball c R) :=
    ⟨differentiableOn_id.prodMk h.regular.differentiableOn,
     continuousOn_id.prodMk h.regular.continuousOn⟩
  have gg : IsClosed (closedBall c R ×ˢ closedBall (0:ℂ) r) := isClosed_closedBall.prod isClosed_closedBall
  have maps : MapsTo (fun z => (z,u z)) (ball c R) (closedBall c R ×ˢ closedBall (0:ℂ) r) :=
    fun z hz => ⟨ball_subset_closedBall hz,
      mem_closedBall_zero_iff.mpr (h.bound z (ball_subset_closedBall hz))⟩
  exact ((gg.diffContOnCl_iff).mpr g).comp gr maps

structure DiscStep (c : ℂ) (R r q : ℝ) (H : ℂ → ℂ → ℂ) : Prop where
  radius : 0 < r
  lower : 0 ≤ q
  upper : q < 1
  regular : OnGraphs c R r H
  maps : ∀ z ∈ closedBall c R, ∀ w : ℂ, ‖w‖ ≤ r → ‖H z w‖ < r
  lip : ∀ z ∈ closedBall c R, ∀ u v : ℂ, ‖u‖ ≤ r → ‖v‖ ≤ r →
    dist (H z u) (H z v) ≤ q * dist u v

namespace DiscStep
variable (h : DiscStep c R r q H)
include h
theorem single {z : ℂ} (hz : z ∈ closedBall c R) {v w : ℂ}
    (a : ‖v‖ ≤ r) (b : ‖w‖ ≤ r) (e : H z v = v) (f : H z w = w) : v = w := by
  by_contra ne
  have d := h.lip z hz v w a b
  rw [e,f] at d
  exact (lt_of_le_of_lt d (mul_lt_of_lt_one_left (dist_pos.mpr ne) h.upper)).false

theorem point (z : ℂ) :
    ∃ t : ℂ, z ∈ closedBall c R → ‖t‖ < r ∧ H z t = t := by
  by_cases hz : z ∈ closedBall c R
  · have m : MapsTo (H z) (closedBall (0:ℂ) r) (closedBall (0:ℂ) r) :=
      fun w hw => mem_closedBall_zero_iff.mpr
        (h.maps z hz w (mem_closedBall_zero_iff.mp hw)).le
    have d : ContractingWith (⟨q,h.lower⟩ : NNReal) (m.restrict _ _ _) :=
      ⟨NNReal.coe_lt_coe.mp h.upper,LipschitzWith.of_dist_le_mul fun x y =>
        h.lip z hz x.val y.val (mem_closedBall_zero_iff.mp x.property)
          (mem_closedBall_zero_iff.mp y.property)⟩
    obtain ⟨t,tb,ht,_⟩ := ContractingWith.exists_fixedPoint' isClosed_closedBall.isComplete
      m d (mem_closedBall_self h.radius.le) (edist_ne_top _ _)
    have eq : H z t = t := ht
    have a := h.maps z hz t (mem_closedBall_zero_iff.mp tb)
    rw [eq] at a
    exact ⟨t, fun _ => ⟨a,eq⟩⟩
  · exact ⟨0,fun e => (hz e).elim⟩

omit h in
def iterate (H : ℂ → ℂ → ℂ) : ℕ → ℂ → ℂ
  | 0 => fun _ => 0
  | n+1 => fun z => H z (iterate H n z)

theorem iterates (n : ℕ) : Graph c R r (iterate H n) := by
  induction n with
  | zero =>
    exact ⟨diffContOnCl_const,fun _ _ => by simpa [iterate] using h.radius.le⟩
  | succ n ih =>
    exact ⟨h.regular _ ih,fun z hz => (h.maps z hz _ (ih.bound z hz)).le⟩

theorem bound (n : ℕ) {z : ℂ} (hz : z ∈ closedBall c R) {t : ℂ}
    (small : ‖t‖ ≤ r) (fix : H z t = t) :
    dist t (iterate H n z) ≤ q^n*r := by
  induction n with
  | zero => simpa [iterate] using small
  | succ n ih =>
    calc
      _ = dist (H z t) (H z (iterate H n z)) := by rw [fix]; rfl
      _ ≤ q * dist t (iterate H n z) := h.lip z hz _ _ small ((h.iterates n).bound z hz)
      _ ≤ q * (q^n*r) := mul_le_mul_of_nonneg_left ih h.lower
      _ = _ := by ring

/-- Uniform convergence gives holomorphy on the open line disc and
continuity even at its boundary. No derivative of the chosen root is assumed. -/
theorem analytic :
    ∃ T : ℂ → ℂ, Graph c R r T ∧ ∀ z ∈ closedBall c R, ‖T z‖ < r ∧ H z (T z) = T z := by
  choose T hT using h.point
  have v : TendstoUniformlyOn (iterate H) T atTop (closedBall c R) := by
    refine Metric.tendstoUniformlyOn_iff.mpr ?_
    intro ε he
    have tend : Tendsto (fun n : ℕ => q^n*r) atTop (𝓝 0) := by
      simpa only [zero_mul] using
        (tendsto_pow_atTop_nhds_zero_of_lt_one h.lower h.upper).mul_const r
    filter_upwards [tend.eventually (gt_mem_nhds he)] with n hn z hz
    exact lt_of_le_of_lt (h.bound n hz (hT z hz).1.le (hT z hz).2) hn
  have d := (v.mono ball_subset_closedBall).tendstoLocallyUniformlyOn.differentiableOn
    (Eventually.of_forall fun n => (h.iterates n).regular.differentiableOn) isOpen_ball
  have g := v.continuousOn (Eventually.frequently
    (Eventually.of_forall fun n => (h.iterates n).regular.continuousOn_ball))
  exact ⟨T,⟨DiffContOnCl.mk_ball d g,fun z hz => (hT z hz).1.le⟩,hT⟩

end DiscStep
end
end AGlob.Basin.Peak

/-!
Derive holomorphic solutions of the section equation from the actual
central-value, derivative and second-derivative tests of event.hpp.
-/
namespace AGlob.Basin.Peak
open Set Filter Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure NewtonTest (c : ℂ) (R r m M a : ℝ) (G D K : ℂ → ℂ → ℂ) : Prop where
  radius : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  regular : OnGraphs c R r G
  central : DiffContOnCl ℂ (fun z => D z 0) (ball c R)
  center : ∀ z ∈ closedBall c R, (D z 0).re ≤ -m
  residual : ∀ z ∈ closedBall c R, ‖G z 0‖ ≤ a
  first_deriv : ∀ z ∈ closedBall c R, ∀ w ∈ closedBall (0:ℂ) r, HasDerivAt (G z) (D z w) w
  next_deriv : ∀ z ∈ closedBall c R, ∀ w ∈ closedBall (0:ℂ) r, HasDerivAt (D z) (K z w) w
  bound : ∀ z ∈ closedBall c R, ∀ w ∈ closedBall (0:ℂ) r, ‖K z w‖ ≤ M

namespace NewtonTest
variable {c : ℂ} {R r m M a : ℝ} {G D K : ℂ → ℂ → ℂ}

def update (G D : ℂ → ℂ → ℂ) (z w : ℂ) := w-G z w / D z 0

variable (h : NewtonTest c R r m M a G D K)
include h
theorem denom {z : ℂ} (hz : z ∈ closedBall c R) : m ≤ ‖D z 0‖ := by
  have b := h.center z hz
  exact le_trans (show m ≤ -(D z 0).re by linarith only [b])
    ((neg_le_abs _).trans (Complex.abs_re_le_norm _))

theorem nz {z : ℂ} (hz : z ∈ closedBall c R) : D z 0 ≠ 0 :=
  norm_pos_iff.mp (h.slope.trans_le (h.denom hz))

theorem regular_update : OnGraphs c R r (update G D) := by
  intro u hu
  have i := h.central.inv fun x hx => h.nz (closure_ball_subset_closedBall hx)
  have f := (h.regular u hu).smul i
  simpa only [update,div_eq_mul_inv,smul_eq_mul,Pi.inv_apply,Pi.sub_def] using hu.regular.sub f

theorem delta {z w : ℂ} (hz : z ∈ closedBall c R) (hw : w ∈ closedBall (0:ℂ) r) :
    ‖D z w - D z 0‖ ≤ r*M := by
  have q := (convex_closedBall (0:ℂ) r).norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun x hx => (h.next_deriv z hz x hx).hasDerivWithinAt) (h.bound z hz)
    (mem_closedBall_self h.radius.le) hw
  rw [sub_zero] at q
  exact q.trans ((mul_le_mul_of_nonneg_left (mem_closedBall_zero_iff.mp hw) h.second).trans_eq
    (mul_comm M r))

theorem negative {z w : ℂ} (hz : z ∈ closedBall c R) (hw : w ∈ closedBall (0:ℂ) r) :
    (D z w).re < 0 := by
  have b := (le_abs_self _).trans ((Complex.abs_re_le_norm _).trans (h.delta hz hw))
  rw [Complex.sub_re] at b
  linarith only [h.center z hz, h.strict,b]

theorem lip {z : ℂ} (hz : z ∈ closedBall c R) (u v : ℂ)
    (hu : ‖u‖ ≤ r) (hv : ‖v‖ ≤ r) :
    dist (update G D z u) (update G D z v) ≤ r*M/m * dist u v := by
  have d : ∀ w ∈ closedBall (0:ℂ) r, HasDerivWithinAt (update G D z)
      (1-D z w/D z 0) (closedBall (0:ℂ) r) w := by
    intro w hw
    exact ((hasDerivAt_id' w).sub ((h.first_deriv z hz w hw).div_const _)).hasDerivWithinAt
  have b : ∀ w ∈ closedBall (0:ℂ) r, ‖1-D z w/D z 0‖ ≤ r*M/m := by
    intro w hw
    have e : 1-D z w/D z 0 = (D z 0-D z w)/D z 0 := by
      rw [sub_div,div_self (h.nz hz)]
    rw [e,norm_div,norm_sub_rev]
    exact div_le_div₀ (mul_nonneg h.radius.le h.second) (h.delta hz hw)
      h.slope (h.denom hz)
  rw [dist_eq_norm,dist_eq_norm]
  exact (convex_closedBall (0:ℂ) r).norm_image_sub_le_of_norm_hasDerivWithin_le d b
    (mem_closedBall_zero_iff.mpr hv) (mem_closedBall_zero_iff.mpr hu)

theorem maps {z : ℂ} (hz : z ∈ closedBall c R) (w : ℂ) (hw : ‖w‖ ≤ r) :
    ‖update G D z w‖ < r := by
  have s := h.lip hz w 0 hw (by simpa using h.radius.le)
  rw [dist_eq_norm,dist_zero_right] at s
  have z0 : ‖update G D z 0‖ ≤ a/m := by
    rw [update,zero_sub,norm_neg,norm_div]
    exact div_le_div₀ h.initial (h.residual z hz) h.slope (h.denom hz)
  have cost : r*M/m*r+a/m < r := by
    rw [div_mul_eq_mul_div,← add_div,div_lt_iff₀ h.slope]
    linarith only [h.room]
  have sp := s.trans (mul_le_mul_of_nonneg_left hw
    (div_nonneg (mul_nonneg h.radius.le h.second) h.slope.le))
  exact lt_of_le_of_lt ((norm_le_norm_sub_add _ _).trans (add_le_add sp z0)) cost

theorem disc : DiscStep c R r (r*M/m) (update G D) :=
  ⟨h.radius,div_nonneg (mul_nonneg h.radius.le h.second) h.slope.le,
   (div_lt_one h.slope).mpr h.strict,h.regular_update,
   fun _ hz => h.maps hz, fun _ hz => h.lip hz⟩

theorem zero_iff {z : ℂ} (hz : z ∈ closedBall c R) (w : ℂ) :
    update G D z w = w ↔ G z w = 0 := by
  simp [update,div_eq_zero_iff,h.nz hz]

/-- At every complex input on the closed line disc there is a unique zero
in the closed time disc. Its time correction is holomorphic on the interior. -/
theorem analytic_root :
    ∃ T : ℂ → ℂ, Graph c R r T ∧ ∀ z ∈ closedBall c R,
      ‖T z‖ < r ∧ G z (T z) = 0 ∧ (D z (T z)).re < 0 ∧
        ∀ w, ‖w‖ ≤ r → G z w = 0 → w = T z := by
  obtain ⟨T,ht,t⟩ := h.disc.analytic
  refine ⟨T,ht,fun z hz => ?_⟩
  obtain ⟨small,fix⟩ := t z hz
  exact ⟨small,(h.zero_iff hz _).mp fix,
    h.negative hz (mem_closedBall_zero_iff.mpr small.le),
    fun w hw zero => h.disc.single hz hw small.le ((h.zero_iff hz _).mpr zero) fix⟩

end NewtonTest
end
end AGlob.Basin.Peak

/-!
Derive the row inequality from the complex enclosure of the output
evaluated at any actual zero. Includes continuity at the endpoints.
-/
namespace AGlob.Basin.Peak
open Set Filter Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {c : ℂ} {R r m M a : ℝ} {G D K : ℂ → ℂ → ℂ}

/-- For real input the event equation commutes with complex conjugation. -/
def SymmetricEquation (c : ℂ) (R r : ℝ) (G : ℂ → ℂ → ℂ) : Prop :=
  ∀ u : ℝ, (u:ℂ) ∈ closedBall c R → ∀ w : ℂ, ‖w‖ ≤ r →
    G u (starRingEnd ℂ w) = starRingEnd ℂ (G u w)

theorem NewtonTest.real_root (h : NewtonTest c R r m M a G D K)
    (sym : SymmetricEquation c R r G) :
    ∃ T : ℂ → ℂ, Graph c R r T ∧
      (∀ z ∈ closedBall c R, ‖T z‖ < r ∧ G z (T z) = 0 ∧ (D z (T z)).re < 0) ∧
      ∀ u : ℝ, (u:ℂ) ∈ closedBall c R → (T u).im = 0 := by
  obtain ⟨T,ht,t⟩ := h.analytic_root
  refine ⟨T,ht,fun z hz => ⟨(t z hz).1,(t z hz).2.1,(t z hz).2.2.1⟩,?_⟩
  intro u hu
  obtain ⟨d,e,_,unique⟩ := t u hu
  apply Complex.conj_eq_iff_im.mp
  apply unique
  · rw [Complex.norm_conj]
    exact d.le
  · rw [sym u hu _ d.le,e,map_zero]

/-- At each chord location t the external data consist of a pre-event
flow, its time derivatives, a readout, and a polynomial with error.
The readout identity is only needed on the real segment. -/
structure NewtonRow (f : ℝ → ℝ) (l t : ℝ) where
  R : ℝ
  r : ℝ
  m : ℝ
  M : ℝ
  a : ℝ
  ε : ℝ
  G : ℂ → ℂ → ℂ
  D : ℂ → ℂ → ℂ
  K : ℂ → ℂ → ℂ
  Y : ℂ → ℂ → ℂ
  P : ℂ → ℂ
  d : ℂ
  pos : 0 < R
  test : NewtonTest t R r m M a G D K
  sym : SymmetricEquation t R r G
  output : OnGraphs t R r Y
  poly : DiffContOnCl ℂ P (ball (t:ℂ) R)
  deriv : HasDerivAt P d (t:ℂ)
  error : ∀ z ∈ sphere (t:ℂ) R, ∀ w : ℂ, ‖w‖ < r → G z w = 0 → ‖Y z w-P z‖ ≤ ε
  small : |d.re| + ε/R < 1
  agrees : ∀ u ∈ Icc (0:ℝ) l, (u:ℂ) ∈ closedBall (t:ℂ) R →
    ∀ w : ℂ, ‖w‖ < r → w.im = 0 → G u w = 0 → (D u w).re < 0 → f u = (Y u w).re

namespace NewtonRow
variable {f : ℝ → ℝ} {l t : ℝ} (h : NewtonRow f l t)

theorem comparison :
    ∃ H : ℂ → ℂ, DiffContOnCl ℂ H (ball (t:ℂ) h.R) ∧
      (∀ z ∈ sphere (t:ℂ) h.R, ‖H z-h.P z‖ ≤ h.ε) ∧
      ∀ᶠ u in 𝓝 t, u ∈ Icc (0:ℝ) l → f u = (H u).re := by
  obtain ⟨T,g,b,d⟩ := h.test.real_root h.sym
  refine ⟨_,h.output T g,?_,?_⟩
  · intro z hz
    obtain ⟨a,e,_⟩ := b z (sphere_subset_closedBall hz)
    exact h.error z hz _ a e
  · have c : ∀ᶠ u : ℝ in 𝓝 t, (u:ℂ) ∈ closedBall (t:ℂ) h.R :=
      Complex.continuous_ofReal.continuousAt.eventually (closedBall_mem_nhds _ h.pos)
    filter_upwards [c] with u hu hl
    obtain ⟨a,e,n⟩ := b u hu
    exact h.agrees u hl hu _ a (d u hu) e n

include h in
theorem continuous (ht : t ∈ Icc (0:ℝ) l) : ContinuousWithinAt f (Icc 0 l) t := by
  obtain ⟨H,d,_,eq⟩ := h.comparison
  have v := d.differentiableAt isOpen_ball (mem_ball_self h.pos)
  refine v.hasDerivAt.real_of_complex.continuousAt.continuousWithinAt.congr_of_eventuallyEq_of_mem
    ?_ ht
  filter_upwards [eq.filter_mono nhdsWithin_le_nhds,self_mem_nhdsWithin] with u he hu
  exact he hu

include h in
theorem row (ht : t ∈ Ioo (0:ℝ) l) : RowTest f t := by
  obtain ⟨H,d,b,eq⟩ := h.comparison
  refine ⟨h.R,h.ε,h.d.re,fun u => (h.P u).re,H-h.P,h.pos,h.deriv.real_of_complex,
    d.sub h.poly,b,h.small,?_⟩
  filter_upwards [eq,Icc_mem_nhds ht.1 ht.2] with u he hu
  rw [he hu,Pi.sub_apply,Complex.sub_re]
  ring

end NewtonRow

def NewtonSegment (f : ℝ → ℝ) (l : ℝ) : Prop :=
    ∀ t ∈ Icc (0:ℝ) l, Nonempty (NewtonRow f l t)

theorem NewtonSegment.along {f : ℝ → ℝ} {l : ℝ} (h : NewtonSegment f l) : Along f l :=
  ⟨fun t ht => (h t ht).some.continuous ht,
   fun t ht => (h t (Ioo_subset_Icc_self ht)).some.row ht⟩

end
end AGlob.Basin.Peak

/-! A strict slope on a moving real interval constructs a continuous
time of crossing from pointwise bounds. -/
namespace AGlob.Basin.Peak
open Set Filter Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure ZeroBox (F : ℝ → ℝ) (p r : ℝ) : Prop where
  pos : 0 < r
  past : 0 < p-r
  slope : ∃ d > 0, |F p| < d*r ∧ ∀ t ∈ Icc (p-r) (p+r), ∃ u ≤ -d, HasDerivAt F u t

open Classical in
def selectZero (F : ℝ → ℝ) (p r : ℝ) :=
  if h : ∃ t ∈ Ioo (p-r) (p+r), F t = 0 then h.choose else 0

namespace ZeroBox
variable {F : ℝ → ℝ} {p r d : ℝ}

private theorem decrease (hd : ∀ t ∈ Icc (p-r) (p+r), ∃ u ≤ -d, HasDerivAt F u t)
    {s t : ℝ} (hs : p-r ≤ s) (ht : t ≤ p+r) (st : s < t) :
    F t - F s ≤ -d*(t-s) := by
  have m : Icc s t ⊆ Icc (p-r) (p+r) := Icc_subset_Icc hs ht
  have diff : ∀ u ∈ Icc s t, HasDerivAt F (deriv F u) u := by
    intro u hu
    obtain ⟨_,_,a⟩ := hd u (m hu)
    exact a.differentiableAt.hasDerivAt
  have c : ContinuousOn F (Icc s t) :=
    fun u hu => (diff u hu).continuousAt.continuousWithinAt
  obtain ⟨u,hu,e⟩ := exists_hasDerivAt_eq_slope F (deriv F) st c
    (fun z hz => diff z (Ioo_subset_Icc_self hz))
  obtain ⟨v,hv,a⟩ := hd u (m (Ioo_subset_Icc_self hu))
  rw [a.deriv] at e
  exact (div_le_iff₀ (sub_pos.mpr st)).mp (e ▸ hv)

variable (h : ZeroBox F p r)
include h
theorem anti : StrictAntiOn F (Icc (p-r) (p+r)) := by
  obtain ⟨d,hd,_,q⟩ := h.slope
  intro s hs t ht lt
  exact sub_neg.mp (lt_of_le_of_lt (decrease q hs.1 ht.2 lt)
    (mul_neg_of_neg_of_pos (neg_lt_zero.mpr hd) (sub_pos.mpr lt)))

theorem exists_root : ∃ t ∈ Ioo (p-r) (p+r), F t = 0 := by
  obtain ⟨d,_,a,q⟩ := h.slope
  obtain ⟨low,high⟩ := abs_lt.mp a
  have l : p-r < p := sub_lt_self p h.pos
  have u : p < p+r := lt_add_of_pos_right p h.pos
  have fl : 0 < F (p-r) := by
    have := decrease q (le_refl _) u.le l
    linarith only [this,low]
  have fu : F (p+r) < 0 := by
    have := decrease q l.le (le_refl _) u
    linarith only [this,high]
  have c : ContinuousOn F (Icc (p-r) (p+r)) := by
    intro z hz
    obtain ⟨_,_,ht⟩ := q z hz
    exact ht.continuousAt.continuousWithinAt
  exact intermediate_value_Ioo' (l.trans u).le c ⟨fu,fl⟩

theorem selected : selectZero F p r ∈ Ioo (p-r) (p+r) ∧ F (selectZero F p r) = 0 := by
  rw [selectZero,dif_pos h.exists_root]
  exact h.exists_root.choose_spec

theorem before {t : ℝ} (ht : t ∈ Icc (p-r) (p+r)) (a : 0 < F t) :
    t < selectZero F p r := by
  by_contra! e
  have b := h.anti.antitoneOn (Ioo_subset_Icc_self h.selected.1) ht e
  exact a.not_ge (b.trans_eq h.selected.2)

theorem after {t : ℝ} (ht : t ∈ Icc (p-r) (p+r)) (a : F t < 0) :
    selectZero F p r < t := by
  by_contra! e
  have b := h.anti.antitoneOn ht (Ioo_subset_Icc_self h.selected.1) e
  exact a.not_ge (h.selected.2.symm.trans_le b)

end ZeroBox

/-- Continuity uses dependence on the input only at *fixed positive*
times. Neither the lower slope bound nor event times need be supplied
continuously as part of the estimates. -/
theorem selectZero_continuous {X : Type*} [TopologicalSpace X] {S : Set X}
    {p : X → ℝ} {r : ℝ} {F : X → ℝ → ℝ} (pc : ContinuousOn p S)
    (fc : ∀ t, 0 < t → ContinuousOn (fun x => F x t) S)
    (boxes : ∀ x ∈ S, ZeroBox (F x) (p x) r) :
    ContinuousOn (fun x => selectZero (F x) (p x) r) S := by
  intro x hx
  have h := boxes x hx
  let T := selectZero (F x) (p x) r
  have inT : T ∈ Ioo (p x-r) (p x+r) := h.selected.1
  have FT : F x T = 0 := h.selected.2
  have near (s : ℝ) (lo : p x-r < s) (hi : s < p x+r) :
      ∀ᶠ y in 𝓝[S] x, s ∈ Icc (p y-r) (p y+r) := by
    have a := (pc.sub (continuousOn_const (c:=r)) x hx).eventually (gt_mem_nhds lo)
    have b := (pc.add (continuousOn_const (c:=r)) x hx).eventually (lt_mem_nhds hi)
    filter_upwards [a,b] with y l u using ⟨le_of_lt l,le_of_lt u⟩
  apply tendsto_order.mpr
  constructor
  · intro l hl
    obtain ⟨s,hs,st⟩ := exists_between (max_lt hl inT.1)
    obtain ⟨ls,ps⟩ := max_lt_iff.mp hs
    have sp := st.trans inT.2
    have pos : 0 < F x s :=
      FT.symm.trans_lt (h.anti ⟨ps.le,sp.le⟩ (Ioo_subset_Icc_self inT) st)
    have v := (fc s (h.past.trans ps) x hx).eventually (lt_mem_nhds pos)
    filter_upwards [self_mem_nhdsWithin,near s ps sp,v] with y hy si a
    exact ls.trans ((boxes _ hy).before si a)
  · intro u hu
    obtain ⟨s,ts,hs⟩ := exists_between (lt_min hu inT.2)
    obtain ⟨su,sp⟩ := lt_min_iff.mp hs
    have ps := inT.1.trans ts
    have neg : F x s < 0 :=
      (h.anti (Ioo_subset_Icc_self inT) ⟨ps.le,sp.le⟩ ts).trans_eq FT
    have v := (fc s (h.past.trans ps) x hx).eventually (gt_mem_nhds neg)
    filter_upwards [self_mem_nhdsWithin,near s ps sp,v] with y hy si a
    exact ((boxes _ hy).after si a).trans su

end
end AGlob.Basin.Peak

/-! A selected peak is constructed from bounds on the vector field
on an entire real time interval. -/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {b p r : ℝ} {z : State} {S : Set Coord}

theorem parameter_of_open (h : b ∈ Ioo (0:ℝ) 1) : nw b ∈ Ioo (0:ℝ) δ_V :=
  ⟨nw_pos h.1.le h.2,nw_lt h.1 h.2.le⟩

open Classical in
def trajectory (b : ℝ) (z : State) : Path :=
  if h : ∃ x : Path, x 0 = z ∧ IsSolution (nw b) x then h.choose else fun _ => z

theorem trajectory_property (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    trajectory b z 0 = z ∧ IsSolution (nw b) (trajectory b z) := by
  have hn := parameter_of_open hb
  obtain ⟨x,e,a,_⟩ := Entry.initial_value hn.1 hn.2 hz
  have ex : ∃ x : Path, x 0 = z ∧ IsSolution (nw b) x := ⟨x,e,a⟩
  rw [trajectory,dif_pos ex]
  exact ex.choose_spec

def trace (b : ℝ) (z : State) (t : ℝ) := mark b (trajectory b z t)

def delay (b : ℝ) (z : State) (p r : ℝ) := selectZero (trace b z) p r

def atPeak (b : ℝ) (z : State) (p r : ℝ) :=
  read b (trajectory b z (delay b z p r))

/-- Bounds supplied by the last flow step and a time tube. The center
p is only a prediction. No zero or continuous time has to be supplied. -/
structure Bracket (b : ℝ) (z : State) (p r : ℝ) (S : Set Coord) : Prop where
  pos : 0 < r
  past : 0 < p-r
  slope : ∃ d > 0, |trace b z p| < d*r ∧
    ∀ t ∈ Icc (p-r) (p+r), bend b (trajectory b z t) ≤ -d
  image : ∀ t ∈ Icc (p-r) (p+r), trace b z t = 0 → read b (trajectory b z t) ∈ S

namespace Bracket
variable (h : Bracket b z p r S)
include h
theorem zeroBox (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    ZeroBox (trace b z) p r := by
  obtain ⟨d,a,v,w⟩ := h.slope
  refine ⟨h.pos,h.past,d,a,v,?_⟩
  intro t ht
  exact ⟨_,w t ht,mark_deriv hb.1 hb.2 (trajectory_property hb hz).2
    (h.past.trans_le ht.1)⟩

theorem chosen (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    delay b z p r ∈ Ioo (p-r) (p+r) ∧ trace b z (delay b z p r) = 0 :=
  (h.zeroBox hb hz).selected

theorem readout (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) : atPeak b z p r ∈ S :=
  h.image _ (Ioo_subset_Icc_self (h.chosen hb hz).1) (h.chosen hb hz).2

theorem event (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    Event b z (delay b z p r) (atPeak b z p r) := by
  obtain ⟨a,e⟩ := h.chosen hb hz
  obtain ⟨v,u⟩ := trajectory_property hb hz
  refine ⟨(h.past.trans a.1).le,_,(Entry.encode_forward hb.1 hb.2 u).walk _,
    congrArg Entry.encode v,e,?_⟩
  exact congrArg (read b) (Entry.restore_encode _)

theorem moves (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    Moves b z S := ⟨_,h.readout hb hz,_,h.event hb hz⟩

end Bracket

/-- All four families outside the contracting region require only
pointwise interval tests and target bounds on the returned chart. -/
def Delivers (b : ℝ) (z : State) (S : Set Coord) := ∃ p r : ℝ, Bracket b z p r S

theorem Delivers.moves (h : Delivers b z S) (hb : b ∈ Ioo (0:ℝ) 1)
    (hz : InNonnegOrthant z) : Moves b z S := by
  obtain ⟨_,_,a⟩ := h
  exact a.moves hb hz

end
end AGlob.Basin.Peak

/-! Continuity in the input parameter and peak coordinates at fixed finite times. -/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def startAt (v : Input) := put v.1 v.2
def monitor (v : Input) := trace v.1 (startAt v)

theorem startAt_cont {v : Input} (hb : v.1 ∈ Ioo (0:ℝ) 1) (ha : 0 < v.2.1)
    (hw : 0 < W v.1 v.2) : ContinuousAt startAt v := by
  have nn : v.2.1+2 ≠ 0 := by positivity
  have ln : lw v.1 ≠ 0 := (lw_pos hb.1.le).ne'
  have bn := hb.1.ne'
  have cy : ContinuousAt (fun v : Input => Y v.1 v.2) v := by
    unfold Y qw
    have cl : Continuous lw := by unfold lw; fun_prop
    fun_prop
  have cz : ContinuousAt (fun v : Input => Z v.1 v.2) v := by
    unfold Z offS quad qw
    have cl : Continuous lw := by unfold lw; fun_prop
    fun_prop
  have cw : ContinuousAt (fun v : Input => W v.1 v.2) v := by
    unfold W Y shiftQ offT quad qw
    have cl : Continuous lw := by unfold lw; fun_prop
    fun_prop
  have cx : ContinuousAt (fun v : Input => X v.1 v.2) v :=
    ((continuousAt_const.add cz).mul cy).div (continuousAt_const.mul cw) (mul_pos gg_pos hw).ne'
  apply continuousAt_pi.mpr
  intro i
  fin_cases i <;> simp only [startAt, put, Entry.restore] <;> fun_prop

theorem monitor_cont {S : Set Input}
    (good : ∀ v ∈ S, v.1 ∈ Ioo (0:ℝ) 1 ∧ 0 < v.2.1 ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2)
    (t : ℝ) (ht : 0 < t) : ContinuousOn (fun v => monitor v t) S := by
  let run : Input → Path := fun v => trajectory v.1 (startAt v)
  have run_spec : ∀ v ∈ S, run v 0 = startAt v ∧ IsSolution (nw v.1) (run v) := by
    intro v hv
    obtain ⟨hb,a,z,w⟩ := good v hv
    exact trajectory_property hb (put_nn hb a z w)
  intro v hv
  obtain ⟨hb,a,_,w⟩ := good v hv
  have hN := parameter_of_open hb
  have hn : ContinuousAt (fun u : Input => nw u.1) v := by
    have ln : lw v.1 ≠ 0 := (lw_pos hb.1.le).ne'
    have cl : Continuous lw := by unfold lw; fun_prop
    unfold nw
    fun_prop
  have hs : Tendsto (fun u => run u 0) (𝓝[S] v) (𝓝 (run v 0)) := by
    rw [(run_spec v hv).1]
    refine ((startAt_cont hb a w).tendsto.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with u hu using (run_spec u hu).1.symm
  have sol : ∀ᶠ u in 𝓝[S] v, IsSolution (nw u.1) (run u) := by
    filter_upwards [self_mem_nhdsWithin] with u hu using (run_spec u hu).2
  have h := finite_limit hN (run_spec v hv).2 (a:=fun u : Input => nw u.1) (w:=run)
    hn.continuousWithinAt hs sol ht.le
  exact (mark_cont v.1).continuousAt.tendsto.comp h

end
end AGlob.Basin.Peak

/-!
Input to a contracting tile. Predicted times and numerical enclosures
replace exact hits, selected times, and their continuity.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure PatchData (B : Band) where
  box : Set Input
  closed : IsClosed box
  convex : Convex ℝ box
  p : Input → ℝ
  r : ℝ
  cont : ContinuousOn p (live box)
  start : ∀ v ∈ live box, v.2 ∈ B.rect ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2
  time : ∀ v ∈ live box, 1 ≤ p v-r
  test : ∀ v ∈ live box, Bracket v.1 (startAt v) (p v) r B.middle
  fall : ∀ v ∈ live box, ∀ s ∈ Ioo (p v-r) (p v+r), monitor v s = 0 →
    ∀ t, |t-s| ≤ 0.00199 → bend v.1 (trajectory v.1 (startAt v) t) < 0

namespace PatchData
variable {B : Band} (a : PatchData B)

def clock (v : Input) := delay v.1 (startAt v) (a.p v) a.r
def value (v : Input) := atPeak v.1 (startAt v) (a.p v) a.r

theorem admissible {v : Input} (h : v ∈ live a.box) : InNonnegOrthant (startAt v) :=
  put_nn h.2 (B.amp_pos (a.start v h).1) (a.start v h).2.1 (a.start v h).2.2

theorem clock_cont : ContinuousOn a.clock (live a.box) := by
  apply selectZero_continuous (F:=monitor) a.cont
  · exact monitor_cont fun v hv =>
      ⟨hv.2,B.amp_pos (a.start v hv).1,(a.start v hv).2⟩
  · exact fun v hv => (a.test v hv).zeroBox hv.2 (a.admissible hv)

theorem root {v : Input} (hv : v ∈ live a.box) :
    a.clock v ∈ Ioo (a.p v-a.r) (a.p v+a.r) ∧ monitor v (a.clock v) = 0 :=
  (a.test v hv).chosen hv.2 (a.admissible hv)

theorem min_time {v : Input} (hv : v ∈ live a.box) : 1 ≤ a.clock v :=
  (a.time _ hv).trans (a.root hv).1.1.le

theorem interior {v : Input} (hv : v ∈ live a.box) : a.value v ∈ B.middle :=
  (a.test v hv).readout hv.2 (a.admissible hv)

theorem hits {v : Input} (hv : v ∈ live a.box) :
    Hit (nw v.1) (startAt v) (a.clock v) (put v.1 (a.value v)) :=
  ((a.test v hv).event hv.2 (a.admissible hv)).hit hv.2 (a.admissible hv)
    (B.amp_pos (B.sub (a.interior hv)))

theorem peak {v : Input} (hv : v ∈ live a.box) :
    mark v.1 (put v.1 (a.value v)) = 0 := by
  obtain ⟨e,d⟩ := trajectory_property hv.2 (a.admissible hv)
  have f := (a.hits hv).along (parameter_of_open hv.2) d le_rfl e
  rw [zero_add] at f
  rw [←f]
  exact (a.root hv).2

theorem tube {v : Input} (hv : v ∈ live a.box) : Tube v.1 v.2 (a.clock v) := by
  intro x hx ex t ht
  obtain ⟨e,d⟩ := trajectory_property hv.2 (a.admissible hv)
  have t0 : 0 ≤ t := by linarith only [a.min_time hv,(abs_le.mp ht).1]
  rw [unique (parameter_of_open hv.2) hx d (ex.trans e.symm) t0]
  exact a.fall _ hv _ (a.root hv).1 (a.root hv).2 t ht

def patch : Patch B where
  box := a.box
  closed := a.closed
  convex := a.convex
  time := a.clock
  out := a.value
  cont := a.clock_cont
  start := a.start
  into := fun _ h => a.interior h
  delay := fun _ h => a.min_time h
  hit := fun _ h => a.hits h
  peak := fun _ h => a.peak h
  tube := fun _ h => a.tube h

theorem corner {d : PatchData B} {v : Input} (hv : v ∈ live a.box ∩ live d.box)
    (h : |a.p v-d.p v|+a.r+d.r ≤ 0.00191) :
    |a.patch.time v-d.patch.time v| ≤ 0.00191 := by
  obtain ⟨h1,h2⟩ := (a.root hv.1).1
  obtain ⟨h3,h4⟩ := (d.root hv.2).1
  change |a.clock v-d.clock v| ≤ 0.00191
  exact abs_le.mpr ⟨by linarith only [h,h1,h4,neg_le_abs (a.p v-d.p v)],
                    by linarith only [h,h2,h3,le_abs_self (a.p v-d.p v)]⟩

end PatchData
end
end AGlob.Basin.Peak

/-! The global reduction with explicit slope and derivative tests.
The remaining input is numerical and analytic information about the flow.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Metric Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {b : ℝ} {B : Band}

def NewtonLines (f : Coord → Coord) (w : Coord ≃L[ℝ] Coord) (u v : Coord) : Prop :=
  let l := dist (w u) (w v)
  let F := fun t => w (f (chord u v l t))
  NewtonSegment (fun t => (F t).1) l ∧
  NewtonSegment (fun t => (F t).2.1) l ∧
  NewtonSegment (fun t => (F t).2.2) l

theorem NewtonLines.lines {f : Coord → Coord} {w : Coord ≃L[ℝ] Coord} {u v : Coord}
    (h : NewtonLines f w u v) : LineBounds f w u v :=
  ⟨h.1.along,h.2.1.along,h.2.2.along⟩

structure CoverData (b : ℝ) (B : Band) where
  tiles : Set (PatchData B)
  finite : tiles.Finite
  weight : Coord ≃L[ℝ] Coord
  covers : ∀ u ∈ B.rect, ∃ p ∈ tiles, (b,u) ∈ p.box
  test : ∀ p ∈ tiles, ∀ u ∈ B.rect, (b,u) ∈ p.box → ∀ v ∈ B.rect, (b,v) ∈ p.box → u ≠ v →
    NewtonLines (fun x => p.value (b,x)) weight u v
  corners : ∀ p ∈ tiles, ∀ q ∈ tiles, p ≠ q → (live p.box ∩ live q.box).Nonempty →
    ∃ a ∈ live p.box ∩ live q.box, |p.p a-q.p a|+p.r+q.r ≤ 0.00191

def CoverData.toCover (c : CoverData b B) : Cover b B where
  tiles := PatchData.patch '' c.tiles
  finite := c.finite.image _
  weight := c.weight
  covers := by
    intro u hu
    obtain ⟨p,hp,e⟩ := c.covers u hu
    exact ⟨p.patch,mem_image_of_mem _ hp,e⟩
  test := by
    rintro _ ⟨p,hp,rfl⟩ u hu v hv ne
    exact (c.test p hp u hu.1 hu.2 v hv.1 hv.2 ne).lines
  corners := by
    rintro _ ⟨p,hp,rfl⟩ _ ⟨q,hq,rfl⟩ ne w
    obtain ⟨a,ma,eq⟩ := c.corners p hp q hq (fun e => ne (congrArg _ e)) w
    exact ⟨a,ma,p.corner ma eq⟩

structure ProgressData (b : ℝ) (B : Band) : Prop where
  lower : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → u.1 < B.l →
    Delivers b (put b u) {v ∈ B.wide | 1.00000005 < v.1/u.1 ∧ v.1 < B.h}
  upper : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → B.h < u.1 →
    Delivers b (put b u) {v ∈ B.wide | B.l < v.1 ∧ v.1/u.1 < 0.99999995}
  intermediate : ∀ u ∈ entry b, InNonnegOrthant (put b u) →
    u ∈ B.wide ∨ Delivers b (put b u) B.wide
  trough : ∀ z, TroughPoint b z → Delivers b (physical b z) (entry b)
  upward : ∀ z, UpPoint b z → Delivers b (physical b z) (entry b)

theorem ProgressData.transfers (d : ProgressData b B) (hb : b ∈ Ioo (0:ℝ) 1) :
    Transfers b B where
  lower := fun u a n h => (d.lower u a n h).moves hb n
  upper := fun u a n h => (d.upper u a n h).moves hb n
  intermediate := fun u a n => (d.intermediate u a n).imp_right fun h => h.moves hb n
  trough := fun z h => (d.trough z h).moves hb (low_nn hb h)
  upward := fun z h => (d.upward z h).moves hb (up_nn hb h)

/-- The external prerequisites use the real flow on intervals, bounds on
complex extensions before solving for the event time, and polynomial errors.
No exact event map, fixed point or global asymptotic property is a hypothesis. -/
def FlowEstimates : Prop :=
  ∀ r ∈ rows, ∀ h : Good r, ∀ b : ℝ, 0.87899 ≤ b → b < 1 → r.covers b →
    Nonempty (CoverData b (r.band h)) ∧ ProgressData b (r.band h)

theorem FlowEstimates.events (d : FlowEstimates) : LocalEvents := by
  intro r hr hr' b lo hi cut
  obtain ⟨⟨c⟩,p⟩ := d r hr hr' b lo hi cut
  exact ⟨⟨c.toCover⟩,p.transfers ⟨lt_of_lt_of_le (by norm_num) lo,hi⟩⟩

end
end AGlob.Basin.Peak

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
theorem wide_of_estimates (data : FlowEstimates) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_events data.events
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.DiscStep.analytic
#print axioms AGlob.Basin.Peak.NewtonTest.analytic_root
#print axioms AGlob.Basin.Peak.NewtonTest.real_root
#print axioms AGlob.Basin.Peak.NewtonRow.row
#print axioms AGlob.Basin.Peak.NewtonSegment.along
#print axioms AGlob.Basin.Peak.selectZero_continuous
#print axioms AGlob.Basin.Peak.Bracket.event
#print axioms AGlob.Basin.Peak.Delivers.moves
#print axioms AGlob.Basin.Peak.monitor_cont
#print axioms AGlob.Basin.Peak.PatchData.patch
#print axioms AGlob.Basin.Peak.PatchData.corner
#print axioms AGlob.Basin.Peak.CoverData.toCover
#print axioms AGlob.Basin.Peak.ProgressData.transfers
#print axioms AGlob.Basin.Peak.FlowEstimates.events
#print axioms AGlob.Basin.Peak.wide_of_estimates
```

### File `AASFlow`

```lean
/-
Certified complex ODE steps for the Abernathy–Abernathy–Stevens system.
By @0thomas with Codex (GPT-6). Companion to desk #17917, following
the return approach of @rdrd111 in biology PR #590.

Main result AGlob.Basin.Peak.Comparison.Certificate.integrate.
Finite inequalities imply existence and a correlated endpoint enclosure.
Route.sound propagates enclosures through signed time increments.
The polynomial comparison uses the exact coefficients from integrated.
This proves the reduction. Evaluating the inequalities in the C++ and
Python calculations is still external to this Lean file.
-/
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.FinCases
import Mathlib.Data.Fin.VecNotation
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.Calculus.ContDiff.RCLike

set_option format.width 180

/-!
Scalar polynomials for a direct proof of the matrix comparison recurrence.
The upper envelope uses the actual degree-18 polynomial from the checker.
-/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {t : ℝ}

def basis (n : ℕ) (t : ℝ) := t^n / (n.factorial:ℝ)
def partialExp (n : ℕ) (t : ℝ) := ∑ i ∈ Finset.range (n+1), (-1:ℝ)^i * basis i t
def weight (j : ℕ) (t : ℝ) :=
  ∑ i ∈ Finset.range 19,
    (-1:ℝ)^i * t^(i+j+1) / ((i.factorial:ℝ)*j.factorial*((i+j+1:ℕ):ℝ))
def rate (j : ℕ) (t : ℝ) := partialExp 18 t * basis j t

theorem fact_pos (n : ℕ) : 0 < (n.factorial:ℝ) := by exact_mod_cast n.factorial_pos

@[simp] theorem basis_zero (t : ℝ) : basis 0 t = 1 := by simp [basis]
@[simp] theorem partialExp_zero (t : ℝ) : partialExp 0 t = 1 := by simp [partialExp]
@[simp] theorem partialExp_start (n : ℕ) : partialExp n 0 = 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [partialExp,Finset.sum_range_succ,←partialExp]
    simp [ih,basis]
@[simp] theorem weight_start (j : ℕ) : weight j 0 = 0 := by simp [weight]

theorem basis_pos (n : ℕ) (ht : 0 ≤ t) : 0 ≤ basis n t :=
  div_nonneg (pow_nonneg ht n) (fact_pos n).le

theorem basis_next (n : ℕ) (ht : t ∈ Icc (0:ℝ) 1) : basis (n+1) t ≤ basis n t := by
  have a : (n.factorial:ℝ) ≤ ((n+1).factorial:ℝ) := by
    rw [Nat.factorial_succ,Nat.cast_mul]
    exact le_mul_of_one_le_left (fact_pos n).le (by simp)
  have b := pow_nonneg ht.1 n
  exact div_le_div₀ b (by rw [pow_succ]; exact mul_le_of_le_one_right b ht.2) (fact_pos n) a

theorem partialExp_next (n : ℕ) (t : ℝ) : partialExp (n+1) t =
    partialExp n t + (-1:ℝ)^(n+1)*basis (n+1) t := by
  unfold partialExp
  rw [Finset.sum_range_succ]

theorem partialExp_bounds (n : ℕ) (ht : t ∈ Icc (0:ℝ) 1) :
    partialExp n t ∈ Icc (0:ℝ) 1 ∧ partialExp (n+1) t ∈ Icc (0:ℝ) 1 := by
  induction n with
  | zero =>
    rw [partialExp_next,partialExp_zero]
    have a := basis_next 0 ht
    rw [basis_zero] at a
    have b := basis_pos (0+1) ht.1
    norm_num
    constructor <;> linarith
  | succ n ih =>
    refine ⟨ih.2,?_⟩
    obtain ⟨⟨a,b⟩,⟨c,d⟩⟩ := ih
    rw [partialExp_next] at c d
    rw [partialExp_next,partialExp_next,pow_succ (-1:ℝ) (n+1)]
    have pos := basis_pos (n+1+1) ht.1
    have le := basis_next (n+1) ht
    rcases neg_one_pow_eq_or ℝ (n+1) with e|e <;> rw [e] at c d ⊢ <;>
      constructor <;> linarith

theorem basis_deriv (n : ℕ) (t : ℝ) : HasDerivAt (basis (n+1)) (basis n t) t := by
  apply ((hasDerivAt_pow (n+1) t).div_const (((n+1).factorial):ℝ)).congr_deriv
  simp only [Nat.add_sub_cancel,Nat.factorial_succ,Nat.cast_mul,basis]
  have h : ((n+1:ℕ):ℝ) ≠ 0 := by positivity
  have k := fact_pos n
  field_simp

theorem partialExp_deriv (n : ℕ) (t : ℝ) :
    HasDerivAt (partialExp n) ((-1:ℝ)^n*basis n t-partialExp n t) t := by
  induction n with
  | zero => simpa [show partialExp 0 = fun _ => 1 by ext; simp] using hasDerivAt_const t (1:ℝ)
  | succ n ih =>
    rw [show partialExp (n+1) = fun x =>
        partialExp n x + (-1:ℝ)^(n+1)*basis (n+1) x by exact funext (partialExp_next n)]
    apply (ih.fun_add ((basis_deriv n t).const_mul ((-1:ℝ)^(n+1)))).congr_deriv
    rw [pow_succ]
    ring

theorem partialExp_top (t : ℝ) :
    HasDerivAt (partialExp 18) (basis 18 t - partialExp 18 t) t := by
  simpa only [show (-1:ℝ)^18 = 1 by norm_num,one_mul] using partialExp_deriv 18 t

theorem weight_deriv (j : ℕ) (t : ℝ) : HasDerivAt (weight j) (rate j t) t := by
  rw [rate,partialExp,Finset.sum_mul]
  unfold weight
  apply HasDerivAt.fun_sum
  intro i _
  apply (((hasDerivAt_pow (i+j+1) t).const_mul ((-1:ℝ)^i)).div_const
    ((i.factorial:ℝ)*j.factorial*((i+j+1:ℕ):ℝ))).congr_deriv
  rw [Nat.add_sub_cancel,pow_add t i j]
  have h := fact_pos i
  have k := fact_pos j
  have l : 0 < ((i+j+1:ℕ):ℝ) := by positivity
  unfold basis
  field_simp

theorem weight_one (j : ℕ) :
    weight j 1 = ∑ i ∈ Finset.range 19,
      (-1:ℝ)^i / ((i.factorial:ℝ)*j.factorial*((i+j+1:ℕ):ℝ)) := by
  simp [weight]

end
end AGlob.Basin.Peak.Comparison

/-! The 16 polynomial weights are increasing and the derivative of
each dominates the preceding weight minus the weight itself. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {t : ℝ}

theorem order_unit {f g : ℝ → ℝ} (d : ∀ t, HasDerivAt f (g t) t)
    (h : ∀ t ∈ Icc (0:ℝ) 1, 0 ≤ g t) : MonotoneOn f (Icc (0:ℝ) 1) :=
  monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
    (fun t _ => (d t).continuousAt.continuousWithinAt)
    (fun t _ => (d t).hasDerivWithinAt)
    (fun t ht => h t (interior_subset ht))

theorem weight_mono (j : ℕ) : MonotoneOn (weight j) (Icc (0:ℝ) 1) :=
  order_unit (weight_deriv j) fun _ ht =>
    mul_nonneg (partialExp_bounds 18 ht).1.1 (basis_pos j ht.1)

theorem weight_pos (j : ℕ) (ht : t ∈ Icc (0:ℝ) 1) : 0 ≤ weight j t := by
  simpa only [weight_start] using weight_mono j (left_mem_Icc.mpr zero_le_one) ht ht.1

theorem weight_bound (j : ℕ) (ht : t ∈ Icc (0:ℝ) 1) : weight j t ≤ basis (j+1) t := by
  have v := order_unit (fun t => (basis_deriv j t).fun_sub (weight_deriv j t))
    (fun t a => sub_nonneg.mpr (mul_le_of_le_one_left (basis_pos j a.1)
      (partialExp_bounds 18 a).1.2)) (left_mem_Icc.mpr zero_le_one) ht ht.1
  simp only [weight_start,show basis (j+1) 0 = 0 by simp [basis],sub_zero] at v
  exact sub_nonneg.mp v

def forcing : ℕ → ℝ → ℝ
  | 0 => fun _ => 1
  | n+1 => weight n

theorem weight_lo (ht : t ∈ Icc (0:ℝ) 1) :
    1 ≤ partialExp 18 t + weight 0 t := by
  have v := order_unit (fun x => (partialExp_top x).fun_add (weight_deriv 0 x))
    (fun x hx => by
      simp only [rate,basis_zero,mul_one,sub_add_cancel]
      exact basis_pos 18 hx.1) (left_mem_Icc.mpr zero_le_one) ht ht.1
  simpa only [partialExp_start,weight_start,add_zero] using v

theorem weight_step (j : ℕ) (ht : t ∈ Icc (0:ℝ) 1) :
    forcing j t ≤ rate j t + weight j t := by
  cases j with
  | zero => simpa [forcing,rate] using weight_lo ht
  | succ j =>
    have pos (x : ℝ) (hx : x ∈ Icc (0:ℝ) 1) :
        0 ≤ (basis 18 x-partialExp 18 x)*basis (j+1) x + partialExp 18 x*basis j x +
          rate (j+1) x-rate j x := by
      unfold rate
      linarith only [mul_nonneg (basis_pos 18 hx.1) (basis_pos (j+1) hx.1)]
    have v := order_unit (fun x => (((partialExp_top x).fun_mul
      (basis_deriv j x)).fun_add (weight_deriv (j+1) x)).fun_sub (weight_deriv j x)) pos
      (left_mem_Icc.mpr zero_le_one) ht ht.1
    simp only [partialExp_start,show basis (j+1) 0 = 0 by simp [basis],weight_start,weight_start,
      one_mul,add_zero,sub_zero] at v
    exact sub_nonneg.mp v

/-- The entrywise terminal factor is the same 6/17! as in integrated. -/
def tail (t : ℝ) := 6*basis 17 t

theorem tail_deriv (t : ℝ) : HasDerivAt tail (6*basis 16 t) t :=
  (basis_deriv 16 t).const_mul 6

theorem tail_mono : MonotoneOn tail (Icc (0:ℝ) 1) :=
  order_unit tail_deriv fun _ ht => mul_nonneg (by norm_num) (basis_pos 16 ht.1)

theorem tail_step (ht : t ∈ Icc (0:ℝ) 1) :
    weight 15 t + 15*tail t ≤ 6*basis 16 t + tail t := by
  have a : 17*basis 17 t = t*basis 16 t := by
    norm_num [basis,Nat.factorial]
    ring
  have b := mul_le_of_le_one_left (basis_pos 16 ht.1) ht.2
  have d : weight 15 t ≤ basis 16 t := weight_bound 15 ht
  unfold tail
  linarith only [a,b,d,basis_pos 16 ht.1]

theorem tail_one : tail 1 = 6 / ((17:ℕ).factorial : ℝ) := by
  simp [tail,basis,div_eq_mul_inv]

end
end AGlob.Basin.Peak.Comparison

/-! A sequence of polynomial supersolutions. At time one its recursion
uses the same sixteen weights and constant terminal matrix as integrated. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

abbrev Vec := Fin 4 → ℝ
abbrev Mat4 := Fin 4 → Vec

def act (C : Mat4) (v : Vec) (i : Fin 4) := ∑ k, C i k * v k
def total (v : Vec) := ∑ k, v k
def panel (C : Mat4) (f : Vec) : ℕ → ℝ → Vec
  | 0 => fun t _ => tail t * total f
  | n+1 => fun t i => weight (15-n) t * f i + act C (panel C f n t) i
def slope (C : Mat4) (f : Vec) : ℕ → ℝ → Vec
  | 0 => fun t _ => (6*basis 16 t) * total f
  | n+1 => fun t i => rate (15-n) t * f i + act C (slope C f n t) i

structure Valid (C : Mat4) : Prop where
  pos : ∀ i j, 0 ≤ C i j
  rows : ∀ i, ∑ j, C i j ≤ 15

variable {C : Mat4} {f : Vec} {t : ℝ}

theorem act_mono (h : Valid C) {v w : Vec} (d : ∀ j, v j ≤ w j) (i : Fin 4) :
    act C v i ≤ act C w i :=
  Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (d j) (h.pos i j)

theorem act_small (h : Valid C) {v : Vec} {q : ℝ} (p : 0 ≤ q) (d : ∀ j, v j ≤ q) (i : Fin 4) :
    act C v i ≤ 15*q := by
  apply (act_mono (w:=fun _ => q) h d i).trans
  unfold act
  rw [← Finset.sum_mul]
  exact mul_le_mul_of_nonneg_right (h.rows i) p

theorem panel_zero (C : Mat4) (f : Vec) (n : ℕ) (i : Fin 4) : panel C f n 0 i = 0 := by
  induction n generalizing i with
  | zero => simp [panel,tail,basis]
  | succ n ih =>
    rw [panel]
    simp only [weight_start,zero_mul,zero_add,act,ih,mul_zero,Finset.sum_const_zero]

theorem panel_mono (h : Valid C) (a : ∀ i, 0 ≤ f i) (n : ℕ) (i : Fin 4) :
    MonotoneOn (fun t => panel C f n t i) (Icc (0:ℝ) 1) := by
  induction n generalizing i with
  | zero =>
    exact fun _ hx _ hy xy => mul_le_mul_of_nonneg_right (tail_mono hx hy xy)
      (Finset.sum_nonneg fun j _ => a j)
  | succ n ih =>
    intro x hx y hy d
    rw [panel]
    exact add_le_add (mul_le_mul_of_nonneg_right (weight_mono _ hx hy d) (a i))
      (act_mono h (fun j => ih j hx hy d) i)

theorem panel_pos (h : Valid C) (a : ∀ i, 0 ≤ f i) (n : ℕ) (ht : t ∈ Icc (0:ℝ) 1)
    (i : Fin 4) : 0 ≤ panel C f n t i := by
  exact (panel_zero C f n i).symm.trans_le
    (panel_mono h a n i (left_mem_Icc.mpr zero_le_one) ht ht.1)

theorem panel_deriv (C : Mat4) (f : Vec) (n : ℕ) (i : Fin 4) (t : ℝ) :
    HasDerivAt (fun s => panel C f n s i) (slope C f n t i) t := by
  induction n generalizing i with
  | zero => exact (tail_deriv t).mul_const (total f)
  | succ n ih =>
    simp only [panel,slope,act]
    exact ((weight_deriv (15-n) t).mul_const (f i)).fun_add
      (HasDerivAt.fun_sum fun j _ => (ih j).const_mul (C i j))

theorem panel_step (h : Valid C) (a : ∀ i, 0 ≤ f i) (n : ℕ) (hn : n ≤ 16)
    (ht : t ∈ Icc (0:ℝ) 1) (i : Fin 4) :
    forcing (16-n) t * f i + act C (panel C f n t) i ≤
      slope C f n t i + panel C f n t i := by
  induction n generalizing i with
  | zero =>
    have ft : 0 ≤ total f := Finset.sum_nonneg (fun j _ => a j)
    have ti : f i ≤ total f := Finset.single_le_sum (f:=f) (fun j _ => a j) (Finset.mem_univ i)
    have m : act C (panel C f 0 t) i ≤ 15*(tail t*total f) :=
      act_small h (panel_pos h a 0 ht i) (fun _ => le_rfl) i
    have d := mul_le_mul_of_nonneg_left ti (weight_pos 15 ht)
    have q := mul_le_mul_of_nonneg_right (tail_step ht) ft
    change weight 15 t * f i + act C (panel C f 0 t) i ≤ 6*basis 16 t * total f + tail t*total f
    linarith only [q,m,d]
  | succ n ih =>
    have kn : n ≤ 15 := by omega
    have nk : 16-n = (15-n)+1 := by omega
    have kp : 16-(n+1) = 15-n := by omega
    have w := mul_le_mul_of_nonneg_right (weight_step (15-n) ht) (a i)
    have z : act C (panel C f (n+1) t) i ≤
        act C (slope C f n t) i + act C (panel C f n t) i := by
      unfold act
      rw [←Finset.sum_add_distrib]
      apply Finset.sum_le_sum
      intro j _
      rw [←mul_add]
      apply mul_le_mul_of_nonneg_left _ (h.pos i j)
      have v := ih (by omega) j
      rw [nk,forcing] at v
      exact v
    rw [kp,slope]
    conv_rhs => rhs; rw [panel]
    linarith only [w,z]

theorem envelope (h : Valid C) (a : ∀ i, 0 ≤ f i) (ht : t ∈ Icc (0:ℝ) 1) (i : Fin 4) :
    f i + act C (panel C f 16 t) i ≤ slope C f 16 t i + panel C f 16 t i := by
  simpa only [Nat.sub_self,forcing,one_mul] using panel_step h a 16 le_rfl ht i

end
end AGlob.Basin.Peak.Comparison

/-! A comparison principle for continuous errors with differentiable lower
supports wherever positive. Only the left derivative is needed at the end. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def Support (C : Mat4) (f : Vec) (w : ℝ → Vec) (T t : ℝ) (i : Fin 4) :=
  ∃ (g : ℝ → ℝ) (v : ℝ), (∀ s ∈ Icc 0 T, g s ≤ w s i) ∧ g t = w t i ∧
    HasDerivWithinAt g v (Icc 0 T) t ∧ v + w t i ≤ f i + act C (w t) i

variable {C : Mat4} {f : Vec} {w : ℝ → Vec} {T t : ℝ}

theorem maximum_deriv {F : ℝ → ℝ} {v : ℝ} (mx : IsMaxOn F (Icc 0 T) t)
    (ht : t ∈ Icc 0 T) (hp : 0 < t) (d : HasDerivWithinAt F v (Icc 0 T) t) :
    0 ≤ v := by
  have tv : (0:ℝ)-t ∈ posTangentConeAt (Icc 0 T) t :=
    sub_mem_posTangentConeAt_of_segment_subset
      ((convex_Icc 0 T).segment_subset ht (left_mem_Icc.mpr (ht.1.trans ht.2)))
  have m : (0-t)*v ≤ 0 := by
    simpa only [ContinuousLinearMap.smulRight_apply,one_apply_eq_self,smul_eq_mul]
      using! mx.localize.hasFDerivWithinAt_nonpos d.hasFDerivWithinAt tv
  by_contra! no
  exact (mul_pos_of_neg_of_neg (sub_neg.mpr hp) no).not_ge m

/-- At a positive maximum, the diagonal shift and the exponential weight
together outweigh the row sum by at least one. -/
theorem compare (h : Valid C) (a : ∀ i, 0 ≤ f i) (hT : T ∈ Icc (0:ℝ) 1)
    (cont : ∀ i, ContinuousOn (fun s => w s i) (Icc 0 T)) (init : ∀ i, w 0 i ≤ 0)
    (d : ∀ t ∈ Icc 0 T, ∀ i, 0 < w t i → Support C f w T t i) :
    ∀ t ∈ Icc 0 T, ∀ i, w t i ≤ panel C f 16 t i := by
  let H := fun i s => (w s i - panel C f 16 s i) * Real.exp (-15*s)
  have hc : ∀ i, ContinuousOn (H i) (Icc 0 T) := by
    intro i
    have cp : Continuous (fun s => panel C f 16 s i) :=
      continuous_iff_continuousAt.mpr fun s => (panel_deriv C f 16 i s).continuousAt
    exact ((cont i).sub cp.continuousOn).mul (by fun_prop)
  choose s hs best using fun i => isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr hT.1) (hc i)
  obtain ⟨i,_,mi⟩ := Finset.exists_max_image (Finset.univ : Finset (Fin 4))
    (fun j => H j (s j)) Finset.univ_nonempty
  let u := s i
  have hu : u ∈ Icc 0 T := hs i
  have hu' : u ∈ Icc (0:ℝ) 1 := ⟨hu.1,hu.2.trans hT.2⟩
  have high : ∀ j, ∀ r ∈ Icc 0 T, H j r ≤ H i u :=
    fun j _ hr => ((best j) hr).trans (mi j (Finset.mem_univ _))
  intro t ht k
  by_contra! bad
  have positive : 0 < H i u := (mul_pos (sub_pos.mpr bad) (Real.exp_pos _)).trans_le
    (high k t ht)
  let D := w u i - panel C f 16 u i
  have gap : 0 < D := pos_of_mul_pos_left positive (Real.exp_pos _).le
  have wi : 0 < w u i := (panel_pos h a 16 hu' i).trans_lt (sub_pos.mp gap)
  have pu : 0 < u := lt_of_le_of_ne hu.1 fun eq => wi.not_ge (eq ▸ init i)
  have row : act C (w u) i - act C (panel C f 16 u) i ≤ 15*D := by
    have q : ∀ j, w u j - panel C f 16 u j ≤ D :=
      fun j => le_of_mul_le_mul_right (high j u hu) (Real.exp_pos _)
    simpa only [act,mul_sub,Finset.sum_sub_distrib] using act_small h gap.le q i
  obtain ⟨g,v,gl,gu,gd,gv⟩ := d u hu i wi
  let L := fun r => (g r - panel C f 16 r i) * Real.exp (-15*r)
  have lm : IsMaxOn L (Icc 0 T) u := by
    intro r hr
    change L r ≤ L u
    calc L r
      _ ≤ H i r := mul_le_mul_of_nonneg_right (sub_le_sub (gl r hr) le_rfl) (Real.exp_pos _).le
      _ ≤ H i u := high i r hr
      _ = L u := by simp only [H,L,gu]
  have dq : HasDerivAt (fun r : ℝ => Real.exp (-15*r)) (Real.exp (-15*u)*(-15)) u := by
    simpa using ((hasDerivAt_id' u).const_mul (-15)).exp
  have ge := maximum_deriv lm hu pu
    ((gd.fun_sub (panel_deriv C f 16 i u).hasDerivWithinAt).fun_mul dq.hasDerivWithinAt)
  rw [gu] at ge
  have ne : v - slope C f 16 u i - 15*D < 0 := by
    unfold D at *
    linarith only [row,gv,envelope h a hu' i,gap]
  have z := mul_neg_of_neg_of_pos ne (Real.exp_pos (-15*u))
  unfold D at z
  linarith only [z,ge]

end
end AGlob.Basin.Peak.Comparison

/-! Close the nonlinear estimate by first contact with a closed face.
The comparison hypothesis is required only inside the proposed box. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {C : Mat4} {f b : Vec} {w : ℝ → Vec} {T t : ℝ}

theorem first_contact (cont : ∀ i, ContinuousOn (fun s => w s i) (Icc 0 T))
    (h0 : ∀ i, w 0 i < b i) (bad : ∃ t ∈ Icc 0 T, ∃ i, b i ≤ w t i) :
    ∃ t ∈ Icc 0 T, (∃ i, b i ≤ w t i) ∧ ∀ r ∈ Icc 0 t, ∀ i, w r i ≤ b i := by
  let S := ⋃ i, (Icc 0 T) ∩ (fun t => w t i) ⁻¹' (Ici (b i))
  have compact : IsCompact S := by
    refine isCompact_iUnion fun i => ?_
    exact isCompact_Icc.of_isClosed_subset
      ((cont i).preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici) inter_subset_left
  obtain ⟨t,ht,i,hi⟩ := bad
  have ne : S.Nonempty := ⟨t,mem_iUnion.mpr ⟨i,ht,hi⟩⟩
  obtain ⟨m,hm,early⟩ := compact.exists_isMinOn ne continuousOn_id
  obtain ⟨j,hj,hb⟩ := mem_iUnion.mp hm
  refine ⟨m,hj,⟨j,hb⟩,?_⟩
  intro r hr k
  by_contra! over
  have rt : r ≤ T := hr.2.trans hj.2
  obtain ⟨s,hs,eq⟩ := intermediate_value_Ico hr.1 ((cont k).mono (Icc_subset_Icc_right rt))
    (show b k ∈ Ico (w 0 k) (w r k) from ⟨(h0 k).le,over⟩)
  have ss : s ∈ S := mem_iUnion.mpr ⟨k,⟨hs.1,hs.2.le.trans rt⟩,eq.ge⟩
  exact (hs.2.trans_le hr.2).not_ge (early ss)

theorem bootstrap (h : Valid C) (a : ∀ i, 0 ≤ f i) (hT : T ∈ Icc (0:ℝ) 1)
    (cont : ∀ i, ContinuousOn (fun s => w s i) (Icc 0 T)) (init : ∀ i, w 0 i ≤ 0)
    (strict : ∀ i, panel C f 16 1 i < b i)
    (d : ∀ t ∈ Icc 0 T, (∀ j, w t j ≤ b j) → ∀ i, 0 < w t i → Support C f w T t i) :
    ∀ t ∈ Icc 0 T, ∀ i, w t i ≤ panel C f 16 t i := by
  have restrict : ∀ r ∈ Icc 0 T, (∀ s ∈ Icc 0 r, ∀ i, w s i ≤ b i) →
      ∀ s ∈ Icc 0 r, ∀ i, w s i ≤ panel C f 16 s i := by
    intro r hr box
    have sub : Icc 0 r ⊆ Icc 0 T := Icc_subset_Icc_right hr.2
    apply compare h a ⟨hr.1,hr.2.trans hT.2⟩ (fun i => (cont i).mono sub) init
    intro s hs i hp
    obtain ⟨g,v,gl,gs,gd,gv⟩ := d s (sub hs) (box s hs) i hp
    exact ⟨g,v,fun u hu => gl u (sub hu),gs,gd.mono sub,gv⟩
  have one : (1:ℝ) ∈ Icc (0:ℝ) 1 := right_mem_Icc.mpr zero_le_one
  have start : ∀ i, w 0 i < b i :=
    fun i => (init i).trans_lt ((panel_pos h a 16 one i).trans_lt (strict i))
  apply restrict T (right_mem_Icc.mpr hT.1)
  intro t ht k
  by_contra! esc
  obtain ⟨r,hr,⟨i,hi⟩,box⟩ := first_contact cont start ⟨t,ht,k,esc.le⟩
  have lo := restrict r hr box r (right_mem_Icc.mpr hr.1) i
  have r1 := hr.2.trans hT.2
  exact (strict i).not_ge (hi.trans (lo.trans (panel_mono h a 16 i ⟨hr.1,r1⟩ one r1)))

end
end AGlob.Basin.Peak.Comparison

/-! A real directional support for a complex error. The diagonal costs
its real part, as used in the shift C = max(0, I + W). -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

abbrev CVec := Fin 4 → ℂ
abbrev CMat := Fin 4 → CVec

def mag (x : CVec) : Vec := fun i => ‖x i‖
def applyC (J : CMat) (x : CVec) (i : Fin 4) := ∑ k, J i k * x k

structure Dominates (C : Mat4) (J : CMat) : Prop where
  diag : ∀ i, (J i i).re + 1 ≤ C i i
  off : ∀ i j, j ≠ i → ‖J i j‖ ≤ C i j

variable {C : Mat4} {f b : Vec} {x : ℝ → CVec} {J : CMat} {T t : ℝ} {i : Fin 4}

theorem polar {z : ℂ} (hz : 0 < ‖z‖) :
    ∃ η : ℂ, ‖η‖ = 1 ∧ η * z = (‖z‖ : ℂ) := by
  refine ⟨starRingEnd ℂ z / (‖z‖:ℂ),?_,?_⟩
  · rw [norm_div,Complex.norm_conj,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hz,div_self hz.ne']
  · rw [div_mul_eq_mul_div,Complex.conj_mul',sq,mul_div_cancel_right₀]
    exact Complex.ofReal_ne_zero.mpr hz.ne'

theorem proj_bound {η : ℂ} (h : ‖η‖ = 1) (z : ℂ) : (η*z).re ≤ ‖z‖ := by
  simpa only [norm_mul,h,one_mul] using Complex.re_le_norm (η*z)

theorem project {y : CVec} {η r : ℂ} (dom : Dominates C J)
    (unit : ‖η‖ = 1) (eq : η * y i = (‖y i‖:ℂ)) (er : ‖r‖ ≤ f i) :
    (η * (applyC J y i + r)).re + mag y i ≤ f i + act C (mag y) i := by
  let S := (Finset.univ : Finset (Fin 4)).erase i
  have off : ‖∑ j ∈ S, J i j * y j‖ ≤ ∑ j ∈ S, C i j * mag y j := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
    intro j hj
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_right (dom.off i j (Finset.mem_erase.mp hj).1) (norm_nonneg _)
  have diag : (η * (J i i * y i)).re + mag y i ≤ C i i * mag y i := by
    rw [mul_left_comm,eq,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,mul_zero,sub_zero]
    simpa only [mag,add_mul,one_mul] using mul_le_mul_of_nonneg_right (dom.diag i) (norm_nonneg (y i))
  have rest := (proj_bound unit _).trans off
  have last := (proj_bound unit _).trans er
  unfold applyC act
  rw [← Finset.add_sum_erase _ (fun j => J i j * y j) (Finset.mem_univ i),
    ← Finset.add_sum_erase _ (fun j => C i j * mag y j) (Finset.mem_univ i),
    mul_add,mul_add,Complex.add_re,Complex.add_re]
  linarith only [diag,rest,last]

theorem support_complex (dom : Dominates C J) {r : ℂ} (er : ‖r‖ ≤ f i)
    (d : HasDerivWithinAt (fun s => x s i) (applyC J (x t) i + r) (Icc 0 T) t)
    (hp : 0 < mag (x t) i) : Support C f (fun s => mag (x s)) T t i := by
  obtain ⟨η,unit,eq⟩ := polar hp
  refine ⟨fun s => (η*x s i).re,(η*(applyC J (x t) i + r)).re,
    fun _ _ => proj_bound unit _,?_,?_,project dom unit eq er⟩
  · simp only [mag,eq,Complex.ofReal_re]
  · exact Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t (d.const_mul η)

theorem step (h : Valid C) (a : ∀ i, 0 ≤ f i) (hT : T ∈ Icc (0:ℝ) 1)
    (cont : ∀ i, ContinuousOn (fun s => x s i) (Icc 0 T)) (init : ∀ i, x 0 i = 0)
    (strict : ∀ i, panel C f 16 1 i < b i)
    (d : ∀ t ∈ Icc 0 T, (∀ j, ‖x t j‖ ≤ b j) → ∃ J : CMat, Dominates C J ∧
      ∀ i, ∃ r : ℂ, ‖r‖ ≤ f i ∧
        HasDerivWithinAt (fun s => x s i) (applyC J (x t) i + r) (Icc 0 T) t) :
    ∀ t ∈ Icc 0 T, ∀ i, ‖x t i‖ ≤ panel C f 16 1 i := by
  have g : ∀ u ∈ Icc 0 T, ∀ i, ‖x u i‖ ≤ panel C f 16 u i := by
    apply bootstrap (w:=fun r => mag (x r)) h a hT (fun i => (cont i).norm)
      (fun i => by simp [mag,init]) strict
    intro u hu box i hp
    obtain ⟨J,dom,ds⟩ := d u hu box
    obtain ⟨r,er,dr⟩ := ds i
    exact support_complex dom er dr hp
  intro u hu i
  have u1 := hu.2.trans hT.2
  exact (g u hu i).trans (panel_mono h a 16 i ⟨hu.1,u1⟩ (right_mem_Icc.mpr zero_le_one) u1)

end
end AGlob.Basin.Peak.Comparison

/-! Correctness of the outward-rounded terminal matrix and the sixteen
backward products. The inequalities correspond to individual scalar
roundings, including the negative terms in the even exponential rule. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def term (i j : ℕ) :=
  (-1:ℝ)^i / ((i.factorial:ℝ)*j.factorial*((i+j+1:ℕ):ℝ))
def prod (C M : Mat4) : Mat4 := fun i j => ∑ k, C i k * M k j
def inc (u : ℝ) (A : Mat4) : Mat4 := fun i j => (if i = j then u else 0) + A i j

structure Horner (C : Mat4) (M : ℕ → Mat4) (U : ℕ → ℕ → ℝ) : Prop where
  start : ∀ i j, 6 / ((17:ℕ).factorial : ℝ) ≤ M 0 i j
  terms : ∀ j ≤ 15, ∀ i < 19, term i j ≤ U i j
  loop : ∀ n < 16, ∀ i j, inc (∑ l ∈ Finset.range 19, U l (15-n)) (prod C (M n)) i j ≤ M (n+1) i j

/-- All the arithmetic in integrated after conversion to real units. -/
def Integrated (C H : Mat4) : Prop :=
  ∃ (M : ℕ → Mat4) (U : ℕ → ℕ → ℝ), Horner C M U ∧ H = M 16

variable {C H : Mat4} {f b : Vec} {M : ℕ → Mat4} {U : ℕ → ℕ → ℝ}

theorem prod_act (C M : Mat4) (f : Vec) (i : Fin 4) :
    act (prod C M) f i = act C (act M f) i := by
  simp only [act,prod,Finset.sum_mul,Finset.mul_sum,mul_assoc]
  exact Finset.sum_comm

theorem inc_act (u : ℝ) (H : Mat4) (f : Vec) (i : Fin 4) :
    act (inc u H) f i = u * f i + act H f i := by
  simp [act,inc,add_mul,Finset.sum_add_distrib,ite_mul]

theorem Horner.bound (h : Valid C) (a : ∀ i, 0 ≤ f i) (d : Horner C M U) (n : ℕ)
    (hn : n ≤ 16) (i : Fin 4) : panel C f n 1 i ≤ act (M n) f i := by
  induction n generalizing i with
  | zero =>
    simp only [panel,tail_one,total,Finset.mul_sum]
    exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right (d.start i j) (a j)
  | succ n ih =>
    have kn : n < 16 := by omega
    let u := ∑ l ∈ Finset.range 19, U l (15-n)
    have m : weight (15-n) 1 ≤ u := by
      simp only [weight,one_pow,mul_one,u]
      exact Finset.sum_le_sum fun j hj => d.terms _ (Nat.sub_le _ _) j (Finset.mem_range.mp hj)
    have e : act (inc u (prod C (M n))) f i ≤ act (M (n+1)) f i :=
      Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right (d.loop n kn i j) (a j)
    rw [inc_act,prod_act] at e
    rw [panel]
    exact (add_le_add (mul_le_mul_of_nonneg_right m (a i))
      (act_mono h (ih (by omega)) i)).trans e

theorem Integrated.bound (d : Integrated C H) (h : Valid C) (a : ∀ i, 0 ≤ f i)
    (i : Fin 4) : panel C f 16 1 i ≤ act H f i := by
  obtain ⟨M,U,m,rfl⟩ := d
  exact m.bound h a 16 le_rfl i

theorem act_charge (H : Mat4) (f q : Vec) (u : ℝ) (i : Fin 4) :
    act H (fun j => f j + u*q j) i = act H f i + u * act H q i := by
  simp only [act,mul_add,Finset.sum_add_distrib,Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- The two matrix actions in a successful outer iteration suffice.
No assumption about the earlier iterations, guesses or stopping rule. -/
theorem inside {x : ℝ → CVec} {T u : ℝ} {q radius : Vec}
    (h : Valid C) (cert : Integrated C H) (a : ∀ i, 0 ≤ f i) (pu : 0 ≤ u) (pq : ∀ j, 0 ≤ q j)
    (hT : T ∈ Icc (0:ℝ) 1) (cont : ∀ i, ContinuousOn (fun s => x s i) (Icc 0 T))
    (init : ∀ i, x 0 i = 0)
    (cost : ∀ i, act H f i + u * act H q i ≤ radius i)
    (strict : ∀ i, radius i < b i)
    (d : ∀ t ∈ Icc 0 T, (∀ j, ‖x t j‖ ≤ b j) → ∃ J : CMat, Dominates C J ∧
      ∀ i, ∃ r : ℂ, ‖r‖ ≤ f i + u*q i ∧
        HasDerivWithinAt (fun s => x s i) (applyC J (x t) i + r) (Icc 0 T) t) :
    ∀ t ∈ Icc 0 T, ∀ i, ‖x t i‖ ≤ radius i := by
  let v : Vec := fun i => f i + u*q i
  have pos : ∀ i, 0 ≤ v i := fun i => add_nonneg (a i) (mul_nonneg pu (pq i))
  have cap : ∀ i, panel C v 16 1 i ≤ radius i := fun i =>
    (cert.bound h pos i).trans ((act_charge H f q u i).trans_le (cost i))
  intro t ht i
  exact (step h pos hT cont init (fun j => (cap j).trans_lt (strict j)) d t ht i).trans (cap i)

end
end AGlob.Basin.Peak.Comparison

/-! Preservation of the same complex disc parameters in every row of a
rounded product. Four additional coordinate discs cover the remainder. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {ι : Type} [Fintype ι]
def combination (V : ι → Vec) (r : ι → ℂ) (i : Fin 4) :=
  ∑ j, (V j i : ℂ) * r j
def hull (V : ι → Vec) (y : CVec) : Prop :=
  ∃ r : ι → ℂ, (∀ j, ‖r j‖ ≤ 1) ∧ ∀ i, y i = combination V r i
def box (b : Vec) (j i : Fin 4) := if i = j then b i else 0
def width (V : ι → Vec) (i : Fin 4) := ∑ j, |V j i|
def asC (D : Mat4) : CMat := fun i j => (D i j : ℂ)

theorem scalar_disc {x : ℂ} {a : ℝ} (h : ‖x‖ ≤ a) :
    ∃ r : ℂ, ‖r‖ ≤ 1 ∧ x = (a:ℂ) * r := by
  rcases (norm_nonneg x).trans h |>.eq_or_lt with ha | ha
  · rw [← ha] at h
    exact ⟨0,by simp,by simp [norm_le_zero_iff.mp h]⟩
  · refine ⟨x / (a:ℂ),?_,(mul_div_cancel₀ _ (Complex.ofReal_ne_zero.mpr ha.ne')).symm⟩
    rw [norm_div,Complex.norm_real,Real.norm_eq_abs,abs_of_pos ha]
    exact (div_le_one ha).mpr h

theorem box_hull {x : CVec} {b : Vec} (h : ∀ i, ‖x i‖ ≤ b i) : hull (box b) x := by
  choose r hr eq using fun i => scalar_disc (h i)
  refine ⟨r,hr,fun i => ?_⟩
  simpa [combination,box,apply_ite Complex.ofReal,ite_mul] using eq i

theorem combine_bound {r : ι → ℂ} (hr : ∀ j, ‖r j‖ ≤ 1) (V : ι → Vec) (i : Fin 4) :
    ‖combination V r i‖ ≤ width V i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro j _
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs]
  exact mul_le_of_le_one_right (abs_nonneg _) (hr j)

theorem hull.width_bound {V : ι → Vec} {y : CVec} (h : hull V y) (i : Fin 4) :
    ‖y i‖ ≤ width V i := by
  obtain ⟨r,hr,eq⟩ := h
  rw [eq]
  exact combine_bound hr V i

theorem action_combination (D : Mat4) (V : ι → Vec) (r : ι → ℂ) (i : Fin 4) :
    applyC (asC D) (combination V r) i = combination (fun j => act D (V j)) r i := by
  simp only [applyC,asC,combination,act,Complex.ofReal_sum,Complex.ofReal_mul,
    Finset.sum_mul,Finset.mul_sum,mul_assoc]
  exact Finset.sum_comm

theorem combo_sub (V W : ι → Vec) (r : ι → ℂ) (i : Fin 4) :
    combination (fun j k => V j k - W j k) r i = combination V r i - combination W r i := by
  simp only [combination,Complex.ofReal_sub,sub_mul,Finset.sum_sub_distrib]

/-- Every old column is propagated once. Summing entrywise roundoff
over the old columns is enough, even when the new errors depend on them. -/
theorem move {D : Mat4} {V W : ι → Vec} {y z : CVec} {radius out : Vec} {eps : ℝ}
    (init : hull V y) (err : ∀ i, ‖z i - applyC (asC D) y i‖ ≤ radius i)
    (roundoff : ∀ j i, |act D (V j) i - W j i| ≤ eps)
    (cost : ∀ i, radius i + Fintype.card ι * eps ≤ out i) :
    hull (Sum.elim W (box out)) z := by
  obtain ⟨r,hr,eq⟩ := init
  have ydef : y = combination V r := funext eq
  have rem : ∀ i, ‖z i - combination W r i‖ ≤ out i := by
    intro i
    have old := err i
    rw [ydef,action_combination] at old
    have small : width (fun j k => act D (V j) k - W j k) i ≤ Fintype.card ι * eps := by
      exact (Finset.sum_le_sum fun j _ => roundoff j i).trans_eq
        (by simp [Finset.sum_const,nsmul_eq_mul])
    have er := (combine_bound hr _ i).trans small
    rw [combo_sub (fun j => act D (V j)) W] at er
    exact (norm_sub_le_norm_sub_add_norm_sub _ (combination (fun j => act D (V j)) r i) _).trans
      ((add_le_add old er).trans (cost i))
  obtain ⟨s,hs,outside⟩ := box_hull (x:=fun i => z i - combination W r i) rem
  refine ⟨Sum.elim r s,?_,?_⟩
  · intro j
    cases j with
    | inl j => exact hr j
    | inr j => exact hs j
  · intro i
    simp only [combination,Fintype.sum_sum_type,Sum.elim_inl,Sum.elim_inr]
    change z i = combination W r i + combination (box out) s i
    exact (eq_add_of_sub_eq' (outside i))

end
end AGlob.Basin.Peak.Comparison

/-! Reduction from the local differential equation about a time polynomial
to the comparison for the error remaining after linear transport. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def cprod (A B : CMat) : CMat := fun i j => ∑ k, A i k * B k j
def bounded (A : CMat) (P : Mat4) : Prop := ∀ i j, ‖A i j‖ ≤ P i j
def unitMat : CMat := fun i j => if i = j then 1 else 0

theorem apply_unitMat (y : CVec) (i : Fin 4) : applyC unitMat y i = y i := by
  simp [applyC,unitMat,ite_mul]

theorem bounded.apply {A : CMat} {P : Mat4} {x : CVec} {b : Vec}
    (h : bounded A P) (xb : ∀ i, ‖x i‖ ≤ b i) (i : Fin 4) : ‖applyC A x i‖ ≤ act P b i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro j _
  rw [norm_mul]
  exact mul_le_mul (h i j) (xb j) (norm_nonneg _) ((norm_nonneg _).trans (h i j))

theorem cprod_apply (A B : CMat) (x : CVec) (i : Fin 4) :
    applyC (cprod A B) x i = applyC A (applyC B x) i := by
  simp only [applyC,cprod,Finset.sum_mul,Finset.mul_sum,mul_assoc]
  exact Finset.sum_comm

theorem apply_sub (A B : CMat) (x : CVec) (i : Fin 4) :
    applyC (A-B) x i = applyC A x i - applyC B x i := by
  simp only [applyC,Pi.sub_apply,sub_mul,Finset.sum_sub_distrib]

theorem sub_apply (A : CMat) (x y : CVec) (i : Fin 4) :
    applyC A (x-y) i = applyC A x i - applyC A y i := by
  simp only [applyC,Pi.sub_apply,mul_sub,Finset.sum_sub_distrib]

theorem apply_deriv {D : ℝ → CMat} {B : CMat} {T t : ℝ} (y : CVec) (i : Fin 4)
    (d : ∀ j, HasDerivWithinAt (fun s => D s i j) (B i j) (Icc 0 T) t) :
    HasDerivWithinAt (fun s => applyC (D s) y i) (applyC B y i) (Icc 0 T) t := by
  exact HasDerivWithinAt.fun_sum (u:=Finset.univ)
    (A:=fun j s => D s i j*y j) (A':=fun j => B i j*y j) fun j _ => (d j).mul_const (y j)

/-- Error w = z - D y. The decomposed forcing includes both the center
matrix residual and the spread of the Jacobian on the full polydisc. -/
theorem split {z : ℝ → CVec} {D : ℝ → CMat} {J A B : CMat} {L R : Mat4}
    {y : CVec} {v p f : Vec} {T t : ℝ} {i : Fin 4} {r : ℂ}
    (ode : HasDerivWithinAt (fun s => z s i) (applyC J (z t) i + r) (Icc 0 T) t)
    (d : ∀ j, HasDerivWithinAt (fun s => D s i j) (B i j) (Icc 0 T) t)
    (spread : bounded (J-A) R) (lin : bounded (cprod A (D t)-B) L)
    (yv : ∀ j, ‖y j‖ ≤ v j) (dp : ∀ j, ‖applyC (D t) y j‖ ≤ p j)
    (charge : ‖r‖ + act L v i + act R p i ≤ f i) :
    ∃ a : ℂ, ‖a‖ ≤ f i ∧ HasDerivWithinAt (fun s => z s i - applyC (D s) y i)
      (applyC J (z t - applyC (D t) y) i + a) (Icc 0 T) t := by
  refine ⟨r + applyC (cprod A (D t)-B) y i + applyC (J-A) (applyC (D t) y) i,?_,?_⟩
  · exact (norm_add_le _ _).trans ((add_le_add
      ((norm_add_le _ _).trans (add_le_add le_rfl (lin.apply yv i))) (spread.apply dp i)).trans charge)
  · have eq : applyC J (z t - applyC (D t) y) i +
        (r + applyC (cprod A (D t)-B) y i + applyC (J-A) (applyC (D t) y) i) =
        applyC J (z t) i + r - applyC B y i := by
      rw [sub_apply,apply_sub,apply_sub,cprod_apply]
      ring
    rw [eq]
    exact ode.fun_sub (apply_deriv y i d)

end
end AGlob.Basin.Peak.Comparison

/-! An error bound at every earlier time, followed by propagation of
the original columns at the endpoint of a successful advance. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

/-- Real upper bounds in physical units. All intermediate rounded values
may overestimate the quantities they bound. -/
structure Budget where
  C : Mat4
  H : Mat4
  P : Mat4
  L : Mat4
  R : Mat4
  input : Vec
  head : Vec
  defect : Vec
  force : Vec
  q : Vec
  u : ℝ
  outer : Vec
  radius : Vec

structure Budget.Validated (b : Budget) : Prop where
  rows : Valid b.C
  integral : Integrated b.C b.H
  positive : ∀ i, 0 ≤ b.force i
  pu : 0 ≤ b.u
  pq : ∀ i, 0 ≤ b.q i
  head : ∀ i, act b.P b.input i ≤ b.head i
  forcing : ∀ i, b.defect i + act b.L b.input i + act b.R b.head i ≤ b.force i
  cost : ∀ i, act b.H b.force i + b.u * act b.H b.q i ≤ b.radius i
  strict : ∀ i, b.radius i < b.outer i

structure Frame where
  J : ℝ → CMat
  A : ℝ → CMat
  D : ℝ → CMat
  B : ℝ → CMat

structure Frame.Encloses (F : Frame) (b : Budget) : Prop where
  begin_eq : F.D 0 = unitMat
  deriv : ∀ t ∈ Icc (0:ℝ) 1, ∀ i j, HasDerivWithinAt (fun s => F.D s i j) (F.B t i j) (Icc 0 1) t
  matrix : ∀ t ∈ Icc (0:ℝ) 1, Dominates b.C (F.J t)
  size : ∀ t ∈ Icc (0:ℝ) 1, bounded (F.D t) b.P
  residual : ∀ t ∈ Icc (0:ℝ) 1, bounded (cprod (F.A t) (F.D t)-F.B t) b.L
  spread : ∀ t ∈ Icc (0:ℝ) 1, bounded (F.J t-F.A t) b.R

/-- A quadratic remainder estimate is only needed on head + outer.
The differential equation itself can be restricted to any existing prefix. -/
structure LocalError (F : Frame) (b : Budget) (z : ℝ → CVec) (T : ℝ) : Prop where
  cont : ∀ i, ContinuousOn (fun s => z s i) (Icc 0 T)
  deriv : ∀ t ∈ Icc 0 T, (∀ j, ‖z t j‖ ≤ b.head j + b.outer j) →
    ∀ i, ∃ r : ℂ, ‖r‖ ≤ b.defect i + b.u*b.q i ∧
      HasDerivWithinAt (fun s => z s i) (applyC (F.J t) (z t) i + r) (Icc 0 T) t

variable {b : Budget} {F : Frame} {z : ℝ → CVec} {T : ℝ}

/-- The two-norm estimates for the linear transport are used separately,
one for its size and one for its differential residual. -/
theorem advance (hb : b.Validated) (hf : F.Encloses b)
    (ht : T ∈ Icc (0:ℝ) 1) (hz : LocalError F b z T) (init : ∀ j, ‖z 0 j‖ ≤ b.input j) :
    ∀ t ∈ Icc 0 T, ∀ i, ‖z t i - applyC (F.D t) (z 0) i‖ ≤ b.radius i := by
  let w := fun s => z s - applyC (F.D s) (z 0)
  have incl : Icc (0:ℝ) T ⊆ Icc (0:ℝ) 1 := Icc_subset_Icc_right ht.2
  have der (t) (u : t ∈ Icc 0 T) (i j) :=
    (hf.deriv t (incl u) i j).mono incl
  have wc : ∀ i, ContinuousOn (fun s => w s i) (Icc 0 T) := fun i =>
    (hz.cont i).sub fun t u => (apply_deriv (z 0) i (der t u i)).continuousWithinAt
  have w0 : ∀ i, w 0 i = 0 := by
    intro i
    simp [w,hf.begin_eq,apply_unitMat]
  apply inside (x:=w) hb.rows hb.integral hb.positive hb.pu hb.pq ht wc w0 hb.cost hb.strict
  intro t u box
  have one := incl u
  have p : ∀ j, ‖applyC (F.D t) (z 0) j‖ ≤ b.head j :=
    fun j => ((hf.size t one).apply init j).trans (hb.head j)
  have bound : ∀ j, ‖z t j‖ ≤ b.head j + b.outer j := by
    intro j
    rw [add_comm]
    exact (norm_le_norm_sub_add _ (applyC (F.D t) (z 0) j)).trans (add_le_add (box j) (p j))
  refine ⟨F.J t,hf.matrix t one,?_⟩
  intro i
  obtain ⟨r,er,dr⟩ := hz.deriv t u bound i
  exact split (f:=fun j => b.force j + b.u*b.q j) dr (der t u i) (hf.spread t one)
    (hf.residual t one) init p (by linarith only [er,hb.forcing i])

theorem state_bound (hb : b.Validated) (hf : F.Encloses b)
    (ht : T ∈ Icc (0:ℝ) 1) (hz : LocalError F b z T) (init : ∀ j, ‖z 0 j‖ ≤ b.input j)
    (t : ℝ) (u : t ∈ Icc 0 T) (i : Fin 4) :
    ‖z t i‖ ≤ b.head i + b.radius i := by
  have one : t ∈ Icc (0:ℝ) 1 := ⟨u.1,u.2.trans ht.2⟩
  have p := ((hf.size t one).apply init i).trans (hb.head i)
  rw [add_comm]
  exact (norm_le_norm_sub_add _ (applyC (F.D t) (z 0) i)).trans
    (add_le_add (advance hb hf ht hz init t u i) p)

/-- End-to-end transfer for one step. The final rounding allowance is
four grid units per input column when eps = 4 · 2^(-80). -/
theorem propagate {ι : Type} [Fintype ι] {V W : ι → Vec} {D : Mat4} {out : Vec} {eps : ℝ}
    (hb : b.Validated) (hf : F.Encloses b) (hz : LocalError F b z 1)
    (hy : hull V (z 0)) (cv : ∀ j, width V j ≤ b.input j) (endpoint : F.D 1 = asC D)
    (roundoff : ∀ j i, |act D (V j) i - W j i| ≤ eps)
    (cost : ∀ i, b.radius i + Fintype.card ι * eps ≤ out i) :
    hull (Sum.elim W (box out)) (z 1) := by
  have one := right_mem_Icc.mpr (show (0:ℝ) ≤ 1 from zero_le_one)
  have last := advance hb hf one hz (fun j => (hy.width_bound j).trans (cv j)) 1 one
  rw [endpoint] at last
  exact move hy last roundoff cost

end
end AGlob.Basin.Peak.Comparison

/-! An entry of the real fundamental polynomial is bounded on the full
time interval by its convex Bernstein coefficients at any degree. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def bern (n i : ℕ) (s : ℝ) := s^i * (1-s)^(n-i) * (n.choose i : ℝ)
def ratio (n i j : ℕ) : ℝ := (i.choose j : ℝ) / n.choose j
def converted (n : ℕ) (a : ℕ → ℝ) (i : ℕ) :=
  ∑ j ∈ Finset.range (n+1), a j * ratio n i j

theorem bern_sum (n : ℕ) (s : ℝ) : ∑ i ∈ Finset.range (n+1), bern n i s = 1 := by
  unfold bern
  rw [←add_pow,add_sub_cancel,one_pow]

theorem bern_pos (n i : ℕ) {s : ℝ} (hs : s ∈ Icc (0:ℝ) 1) : 0 ≤ bern n i s :=
  mul_nonneg (mul_nonneg (pow_nonneg hs.1 i) (pow_nonneg (sub_nonneg.mpr hs.2) _))
    (Nat.cast_nonneg _)

theorem ratio_zero {n i j : ℕ} (h : i < j) : ratio n i j = 0 := by
  simp [ratio,Nat.choose_eq_zero_of_lt h]

theorem bern_term {n j : ℕ} (hj : j ≤ n) (k : ℕ) (s : ℝ) :
    bern n (j+k) s * ratio n (j+k) j = s^j * bern (n-j) k s := by
  have pos : (n.choose j : ℝ) ≠ 0 := by exact_mod_cast (Nat.choose_pos hj).ne'
  have id : (n.choose (j+k) : ℝ) * (j+k).choose j = (n.choose j : ℝ) * (n-j).choose k := by
    have c := Nat.choose_mul (n:=n) (Nat.le_add_right j k)
    rw [Nat.add_sub_cancel_left] at c
    exact_mod_cast c
  simp only [bern,ratio,pow_add,← Nat.sub_sub]
  rw [mul_assoc (s^j*s^k * (1-s)^(n-j-k)), ←mul_div_assoc,id]
  field_simp

theorem bern_power {n j : ℕ} (hj : j ≤ n) (s : ℝ) :
    ∑ i ∈ Finset.range (n+1), bern n i s * ratio n i j = s^j := by
  have split : n+1 = j+(n-j+1) := by omega
  rw [split,Finset.sum_range_add]
  have z : ∑ i ∈ Finset.range j, bern n i s * ratio n i j = 0 := by
    exact Finset.sum_eq_zero fun i hi => by rw [ratio_zero (Finset.mem_range.mp hi),mul_zero]
  rw [z,zero_add]
  simp only [bern_term hj,←Finset.mul_sum,bern_sum,mul_one]

theorem conversion (n : ℕ) (a : ℕ → ℝ) (s : ℝ) :
    ∑ i ∈ Finset.range (n+1), bern n i s * converted n a i =
      ∑ j ∈ Finset.range (n+1), a j * s^j := by
  simp only [converted,Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j hj
  rw [← bern_power (n:=n) (Nat.le_of_lt_succ (Finset.mem_range.mp hj)) s,Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => mul_left_comm _ _ _

theorem convex_bound {n : ℕ} {a : ℕ → ℝ} {s m : ℝ} (hs : s ∈ Icc (0:ℝ) 1)
    (bounds : ∀ i ≤ n, |converted n a i| ≤ m) :
    |∑ j ∈ Finset.range (n+1), a j * s^j| ≤ m := by
  rw [← conversion n a s]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  calc _
    _ ≤ ∑ i ∈ Finset.range (n+1), bern n i s * m := by
      apply Finset.sum_le_sum
      intro i hi
      rw [abs_mul,abs_of_nonneg (bern_pos n i hs)]
      exact mul_le_mul_of_nonneg_left (bounds i (Nat.le_of_lt_succ (Finset.mem_range.mp hi)))
        (bern_pos n i hs)
    _ = m := by rw [←Finset.sum_mul,bern_sum,one_mul]

theorem convert_short {n i : ℕ} (hi : i ≤ n) (a : ℕ → ℝ) :
    converted n a i = a 0 + ∑ j ∈ Finset.range i, a (j+1) * ratio n i (j+1) := by
  have r : n+1 = (i+1)+(n-i) := by omega
  unfold converted
  rw [r,Finset.sum_range_add,Finset.sum_range_succ']
  have z : ∑ j ∈ Finset.range (n-i), a (i+1+j) * ratio n i (i+1+j) = 0 := by
    exact Finset.sum_eq_zero fun j _ => by rw [ratio_zero (by omega : i < i+1+j),mul_zero]
  rw [z,add_zero,add_comm]
  simp [ratio]

/-- At index i only i products use directed division. -/
theorem round_bern {n i : ℕ} {a w : ℕ → ℝ} {eps m : ℝ} (hi : i ≤ n)
    (err : ∀ j < i, |a (j+1)*ratio n i (j+1) - w j| ≤ eps)
    (cost : |a 0 + ∑ j ∈ Finset.range i, w j| + i*eps ≤ m) :
    |converted n a i| ≤ m := by
  let e (j : ℕ) := a (j+1)*ratio n i (j+1) - w j
  have d : |∑ j ∈ Finset.range i, e j| ≤ i*eps := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    exact (Finset.sum_le_sum fun j hj => err j (Finset.mem_range.mp hj)).trans_eq (by simp)
  have eq : converted n a i = a 0 + (∑ j ∈ Finset.range i, w j) + ∑ j ∈ Finset.range i, e j := by
    rw [convert_short hi]
    simp only [e,Finset.sum_sub_distrib]
    ring
  rw [eq]
  exact (abs_add_le _ _).trans ((add_le_add le_rfl d).trans cost)

end
end AGlob.Basin.Peak.Comparison

/-! Time polynomials on the real unit interval with complex coefficients.
Split the rectangular product into its first diagonals and the tail. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def poly (n : ℕ) (a : ℕ → ℂ) (t : ℝ) :=
  ∑ j ∈ Finset.range (n+1), a j * (t:ℂ)^j

def diff (a : ℕ → ℂ) (j : ℕ) := ((j+1:ℕ):ℂ) * a (j+1)

def lower (n : ℕ) (a : ℕ → ℂ) (t : ℝ) :=
  ∑ j ∈ Finset.range n, a j * (t:ℂ)^j

def diagonal (q : ℕ → ℕ → ℂ) (k : ℕ) :=
  ∑ i ∈ Finset.range (k+1), q i (k-i)

def rectangle (n m : ℕ) (q : ℕ → ℕ → ℂ) (t : ℝ) :=
  ∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.range (m+1), q i j * (t:ℂ)^(i+j)

def high (n m k : ℕ) (q : ℕ → ℕ → ℂ) (t : ℝ) :=
  ∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.Ico (k-i) (m+1), q i j * (t:ℂ)^(i+j)

def highNorm (n m k : ℕ) (q : ℕ → ℕ → ℂ) :=
  ∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.Ico (k-i) (m+1), ‖q i j‖

theorem poly_zero (n : ℕ) (a : ℕ → ℂ) : poly n a 0 = a 0 := by
  simp [poly,Finset.sum_range_succ']

theorem poly_one (n : ℕ) (a : ℕ → ℂ) :
    poly n a 1 = ∑ j ∈ Finset.range (n+1), a j := by simp [poly]

theorem poly_real (n : ℕ) (a : ℕ → ℝ) (t : ℝ) :
    poly n (fun j => (a j:ℂ)) t = ↑(∑ j ∈ Finset.range (n+1), a j * t^j) := by
  simp [poly]

theorem poly_deriv (n : ℕ) (a : ℕ → ℂ) (t : ℝ) :
    HasDerivAt (poly n a) (lower n (diff a) t) t := by
  have eq : poly n a = fun s : ℝ =>
      (∑ j ∈ Finset.range n, a (j+1) * (s:ℂ)^(j+1)) + a 0 := by
    funext s
    simp [poly,Finset.sum_range_succ']
  rw [eq]
  refine HasDerivAt.add_const _ (HasDerivAt.fun_sum
    (A:=fun j (s : ℝ) => a (j+1) * (s:ℂ)^(j+1))
    (A':=fun j => diff a j * (t:ℂ)^j) (u:=Finset.range n) ?_)
  intro j _
  apply ((((hasDerivAt_pow (j+1) t).ofReal_comp).const_mul (a (j+1))).congr_of_eventuallyEq
    (by filter_upwards with s; simp)).congr_deriv
  simp [diff]
  ring

theorem split_rect {n m k : ℕ} (hn : k ≤ n+1) (hm : k ≤ m+1) (q : ℕ → ℕ → ℂ) :
    (∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.range (m+1), q i j) =
      (∑ i ∈ Finset.range k, diagonal q i) +
        ∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.Ico (k-i) (m+1), q i j := by
  unfold diagonal
  rw [Finset.sum_range_diag_flip]
  have enlarge : ∑ i ∈ Finset.range (n+1), ∑ j ∈ Finset.range (k-i), q i j =
      ∑ i ∈ Finset.range k, ∑ j ∈ Finset.range (k-i), q i j := by
    symm
    apply Finset.sum_subset (Finset.range_mono hn)
    intro i _ hi
    have d : k ≤ i := le_of_not_gt (fun h => hi (Finset.mem_range.mpr h))
    simp [Nat.sub_eq_zero_of_le d]
  rw [←enlarge,←Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ =>
    (Finset.sum_range_add_sum_Ico (q i) ((Nat.sub_le k i).trans hm)).symm

theorem rectangle_split {n m k : ℕ} (hn : k ≤ n+1) (hm : k ≤ m+1) (q : ℕ → ℕ → ℂ)
    (t : ℝ) : rectangle n m q t = lower k (diagonal q) t + high n m k q t := by
  unfold rectangle high lower
  rw [split_rect hn hm]
  congr 1
  apply Finset.sum_congr rfl
  intro l _
  unfold diagonal
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun i hi => by
    simp only [Nat.add_sub_of_le (Nat.le_of_lt_succ (Finset.mem_range.mp hi))]

theorem poly_mul (n m : ℕ) (a b : ℕ → ℂ) (t : ℝ) :
    poly n a t * poly m b t = rectangle n m (fun i j => a i * b j) t := by
  unfold poly rectangle
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by rw [pow_add]; ring

end
end AGlob.Basin.Peak.Comparison

/-! Transferring coefficient inequalities to uniform enclosures. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {n m k : ℕ} {a b : ℕ → ℂ} {q : ℕ → ℕ → ℂ} {t : ℝ}

theorem on_unit (ht : t ∈ Icc (0:ℝ) 1) (x : ℂ) (l : ℕ) :
    ‖x*(t:ℂ)^l‖ ≤ ‖x‖ := by
  rw [norm_mul,norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg ht.1]
  exact mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ ht.1 ht.2)

theorem high_bound (ht : t ∈ Icc (0:ℝ) 1) :
    ‖high n m k q t‖ ≤ highNorm n m k q := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => on_unit ht _ _)

theorem lower_bound (ht : t ∈ Icc (0:ℝ) 1) :
    ‖lower k a t‖ ≤ ∑ j ∈ Finset.range k, ‖a j‖ :=
  (norm_sum_le _ _).trans (Finset.sum_le_sum fun _ _ => on_unit ht _ _)

def loss (n m k : ℕ) (a : ℕ → ℂ) (q : ℕ → ℕ → ℂ) (b : ℕ → ℂ) :=
  (∑ l ∈ Finset.range k, ‖a l + diagonal q l - b l‖) + highNorm n m k q

theorem bound_loss (ht : t ∈ Icc (0:ℝ) 1) (hn : k ≤ n+1) (hm : k ≤ m+1) :
    ‖lower k a t + rectangle n m q t - lower k b t‖ ≤ loss n m k a q b := by
  have eq : lower k a t + rectangle n m q t - lower k b t =
      lower k (fun l => a l + diagonal q l - b l) t + high n m k q t := by
    rw [rectangle_split hn hm]
    simp only [lower,sub_mul,add_mul,Finset.sum_sub_distrib,Finset.sum_add_distrib]
    ring
  rw [eq]
  exact (norm_add_le _ _).trans (add_le_add (lower_bound ht) (high_bound ht))

theorem bound_series (ht : t ∈ Icc (0:ℝ) 1) :
    ‖poly n a t + rectangle n n q t - lower n b t‖ ≤ loss n n n a q b + ‖a n‖ := by
  have eq : poly n a t + rectangle n n q t - lower n b t =
      (lower n a t + rectangle n n q t - lower n b t) + a n * (t:ℂ)^n := by
    simp only [poly,Finset.sum_range_succ,lower]
    ring
  rw [eq]
  exact (norm_add_le _ _).trans (add_le_add (bound_loss ht (Nat.le_succ _) (Nat.le_succ _))
    (on_unit ht _ _))

theorem bound_fundamental (ht : t ∈ Icc (0:ℝ) 1) (hm : m ≤ n+1) :
    ‖rectangle n m q t - lower m b t‖ ≤
      (∑ j ∈ Finset.range m, ‖diagonal q j - b j‖) + highNorm n m m q := by
  simpa only [lower,loss,zero_mul,Finset.sum_const_zero,zero_add] using
    (bound_loss (a:=fun _ => 0) (q:=q) (b:=b) ht hm (Nat.le_succ m))

variable {c r : ℕ → ℝ}
def midpoly (n : ℕ) (c : ℕ → ℝ) (t : ℝ) := poly n (fun j => (c j:ℂ)) t
def spreadSize (n : ℕ) (r : ℕ → ℝ) := ∑ j ∈ Finset.range (n+1), r j
def upperDiag (n : ℕ) (c : ℕ → ℝ) := c 0 + ∑ j ∈ Finset.range n, max 0 (c (j+1))

theorem spread_bound (ht : t ∈ Icc (0:ℝ) 1) (h : ∀ l ≤ n, ‖a l - (c l:ℂ)‖ ≤ r l) :
    ‖poly n a t - midpoly n c t‖ ≤ spreadSize n r := by
  unfold midpoly poly
  rw [←Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro l hl
  rw [←sub_mul]
  exact (on_unit ht _ _).trans (h l (Nat.le_of_lt_succ (Finset.mem_range.mp hl)))

theorem off_bound (ht : t ∈ Icc (0:ℝ) 1) (h : ∀ l ≤ n, ‖a l - (c l:ℂ)‖ ≤ r l) :
    ‖poly n a t‖ ≤ spreadSize n (fun j => |c j|) + spreadSize n r := by
  have mid : ‖midpoly n c t‖ ≤ spreadSize n (fun j => |c j|) := by
    unfold midpoly poly spreadSize
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
    intro j _
    simpa only [Complex.norm_real,Real.norm_eq_abs] using on_unit ht (c j : ℂ) j
  rw [add_comm]
  exact (norm_le_norm_sub_add _ _).trans (add_le_add (spread_bound ht h) mid)

theorem diag_bound (ht : t ∈ Icc (0:ℝ) 1) (h : ∀ l ≤ n, ‖a l - (c l:ℂ)‖ ≤ r l) :
    (poly n a t).re ≤ upperDiag n c + spreadSize n r := by
  have mid : (midpoly n c t).re ≤ upperDiag n c := by
    rw [midpoly,poly_real,Complex.ofReal_re,Finset.sum_range_succ',upperDiag]
    rw [pow_zero,mul_one,add_comm]
    apply add_le_add le_rfl
    refine Finset.sum_le_sum fun j _ => ?_
    exact (mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_nonneg ht.1 (j+1))).trans
      (mul_le_of_le_one_right (le_max_left _ _) (pow_le_one₀ ht.1 ht.2))
  have rest := (Complex.re_le_norm _).trans (spread_bound ht h)
  rw [Complex.sub_re] at rest
  linarith only [rest,mid]

end
end AGlob.Basin.Peak.Comparison

/-! Reduction of every pointwise hypothesis about the comparison
matrices to the finite coefficient data of Fundamental. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def matSeries (n : ℕ) (A : ℕ → CMat) (t : ℝ) : CMat :=
  fun i j => poly n (fun k => A k i j) t

theorem matSeries_prod (n m : ℕ) (A D : ℕ → CMat) (t : ℝ) (i j : Fin 4) :
    cprod (matSeries n A t) (matSeries m D t) i j =
      rectangle n m (fun r s => cprod (A r) (D s) i j) t := by
  unfold cprod matSeries
  simp only [poly_mul,rectangle,Finset.sum_mul]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_comm

structure Coefficients where
  J : ℕ → CMat
  A : ℕ → Mat4
  D : ℕ → Mat4
  R : ℕ → Mat4

namespace Coefficients
variable (E : Coefficients)

def center := fun n => asC (E.A n)
def transport := fun n => asC (E.D n)
def dc (i j : Fin 4) := fun n => E.transport n i j
def central (i j : Fin 4) := fun n => E.A n i j
def rad (i j : Fin 4) := fun n => E.R n i j
def pair (i j : Fin 4) := fun r s => cprod (E.center r) (E.transport s) i j
def endpoint : Mat4 := fun i j => ∑ n ∈ Finset.range 13, E.D n i j

def frame : Frame where
  J := matSeries 15 E.J
  A := matSeries 15 E.center
  D := matSeries 12 E.transport
  B := fun t i j => lower 12 (diff (E.dc i j)) t

/-- All indices of the certificate refer to coefficients only. -/
structure Check (b : Budget) : Prop where
  start : E.transport 0 = unitMat
  coeff : ∀ i j n, n ≤ 15 → ‖E.J n i j - (E.A n i j:ℂ)‖ ≤ E.R n i j
  spread : ∀ i j, spreadSize 15 (E.rad i j) ≤ b.R i j
  diag : ∀ i, upperDiag 15 (E.central i i) + spreadSize 15 (E.rad i i) + 1 ≤ b.C i i
  off : ∀ i j, j ≠ i →
    spreadSize 15 (fun l => |E.A l i j|) + spreadSize 15 (E.rad i j) ≤ b.C i j
  bern : ∀ i j l, l ≤ 12 → |converted 12 (fun k => E.D k i j) l| ≤ b.P i j
  loss : ∀ i j, (∑ l ∈ Finset.range 12, ‖diagonal (E.pair i j) l - diff (E.dc i j) l‖)
    + highNorm 15 12 12 (E.pair i j) ≤ b.L i j

theorem endpoint_eq : E.frame.D 1 = asC E.endpoint := by
  funext i j
  simp only [frame,matSeries,poly_one,asC,transport,endpoint,Complex.ofReal_sum]

theorem enclose {b : Budget} (ch : E.Check b) : E.frame.Encloses b where
  begin_eq := by
    funext i j
    simp only [frame,matSeries,poly_zero,ch.start]
  deriv := fun t _ i j => (poly_deriv 12 (E.dc i j) t).hasDerivWithinAt
  matrix := by
    intro t ht
    constructor
    · intro i
      exact (add_le_add (diag_bound (a:=fun l => E.J l i i) (c:=E.central i i)
        (r:=E.rad i i) ht (ch.coeff i i)) le_rfl).trans (ch.diag i)
    · intro i j ne
      exact (off_bound (a:=fun l => E.J l i j) (c:=E.central i j)
        (r:=E.rad i j) ht (ch.coeff i j)).trans (ch.off i j ne)
  size := by
    intro t ht i j
    change ‖poly 12 (fun k => (E.D k i j:ℂ)) t‖ ≤ b.P i j
    rw [poly_real 12 (fun k => E.D k i j),Complex.norm_real,Real.norm_eq_abs]
    exact convex_bound ht (ch.bern i j)
  residual := by
    intro t ht i j
    change ‖cprod (matSeries 15 E.center t) (matSeries 12 E.transport t) i j -
      lower 12 (diff (E.dc i j)) t‖ ≤ b.L i j
    rw [matSeries_prod]
    exact (bound_fundamental (q:=E.pair i j) ht (by decide : 12 ≤ 15+1)).trans (ch.loss i j)
  spread := by
    intro t ht i j
    exact (spread_bound (a:=fun l => E.J l i j) (c:=E.central i j)
      (r:=E.rad i j) ht (ch.coeff i j)).trans (ch.spread i j)

end Coefficients
end
end AGlob.Basin.Peak.Comparison

/-! The fundamental matrix calculation charges 5n mesh units in order
n-1 and accumulates the high-degree tail by absolute matrix products. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem sum4_error {a b : Fin 4 → ℝ} {e : ℝ} (h : ∀ i, |a i - b i| ≤ e) :
    |(∑ i, a i) - ∑ i, b i| ≤ 4*e := by
  rw [←Finset.sum_sub_distrib]
  exact (Finset.abs_sum_le_sum_abs _ _).trans
    ((Finset.sum_le_sum fun i _ => h i).trans_eq (by simp))

theorem rounding {n : ℕ} {a b : ℕ → Fin 4 → ℝ} {d e : ℝ}
    (h : ∀ i < n, ∀ k, |a i k - b i k| ≤ e)
    (div : |(∑ i ∈ Finset.range n, ∑ k, b i k) - n*d| ≤ n*e) :
    |(∑ i ∈ Finset.range n, ∑ k, a i k) - n*d| ≤ 5*n*e := by
  have prod : |(∑ i ∈ Finset.range n, ∑ k, a i k) -
      ∑ i ∈ Finset.range n, ∑ k, b i k| ≤ n*(4*e) := by
    rw [← Finset.sum_sub_distrib]
    exact (Finset.abs_sum_le_sum_abs _ _).trans
      ((Finset.sum_le_sum fun i hi => sum4_error (h i (Finset.mem_range.mp hi))).trans_eq (by simp))
  have triangle := abs_sub_le (∑ i ∈ Finset.range n, ∑ k, a i k)
    (∑ i ∈ Finset.range n, ∑ k, b i k) (n*d)
  exact triangle.trans ((add_le_add prod div).trans_eq (by ring))

namespace Coefficients
variable (E : Coefficients)

def residualCost (e : ℝ) :=
  ∑ l ∈ Finset.range 12, 5*((l+1:ℕ):ℝ)*e

def tailCost (i j : Fin 4) :=
  ∑ l ∈ Finset.range 16, ∑ k, |E.A l i k| *
    (∑ s ∈ Finset.Ico (12-l) 13, |E.D s k j|)

theorem tail_charge (i j : Fin 4) : highNorm 15 12 12 (E.pair i j) ≤ E.tailCost i j := by
  apply Finset.sum_le_sum
  intro l _
  simp only [Finset.mul_sum]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro s _
  unfold pair cprod
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro k _
  simp [center,transport,asC,Complex.norm_real,Real.norm_eq_abs]

def Rounded (i j : Fin 4) (l : ℕ) (e : ℝ) : Prop :=
  ∃ w : ℕ → Fin 4 → ℝ, (∀ s < l+1, ∀ k, |E.A s i k * E.D (l-s) k j - w s k| ≤ e) ∧
    |(∑ s ∈ Finset.range (l+1), ∑ k, w s k) - ((l+1:ℕ):ℝ)*E.D (l+1) i j| ≤ ((l+1:ℕ):ℝ)*e

theorem rounded_charge {i j : Fin 4} {l : ℕ} {e : ℝ} (h : E.Rounded i j l e) :
    ‖diagonal (E.pair i j) l - diff (E.dc i j) l‖ ≤ 5*((l+1:ℕ):ℝ)*e := by
  obtain ⟨w,hw,hd⟩ := h
  have z := rounding (a:=fun s k => E.A s i k * E.D (l-s) k j) hw hd
  have eq : diagonal (E.pair i j) l - diff (E.dc i j) l =
      ↑((∑ s ∈ Finset.range (l+1), ∑ k, E.A s i k * E.D (l-s) k j) -
        ((l+1:ℕ):ℝ)*E.D (l+1) i j) := by
    simp [diagonal,pair,cprod,dc,diff,transport,center,asC]
  rw [eq,Complex.norm_real,Real.norm_eq_abs]
  exact z

/-- All rounding errors are charged at the individual operations. -/
structure Arithmetic (b : Budget) (e : ℝ) : Prop where
  start : E.transport 0 = unitMat
  coeff : ∀ i j n, n ≤ 15 → ‖E.J n i j - (E.A n i j:ℂ)‖ ≤ E.R n i j
  spread : ∀ i j, spreadSize 15 (E.rad i j) ≤ b.R i j
  diag : ∀ i, upperDiag 15 (E.central i i) + spreadSize 15 (E.rad i i) + 1 ≤ b.C i i
  off : ∀ i j, j ≠ i →
    spreadSize 15 (fun l => |E.A l i j|) + spreadSize 15 (E.rad i j) ≤ b.C i j
  converted : ∀ i j l, l ≤ 12 → ∃ w : ℕ → ℝ,
    (∀ k < l, |E.D (k+1) i j * ratio 12 l (k+1) - w k| ≤ e) ∧
      |E.D 0 i j + ∑ k ∈ Finset.range l, w k| + l*e ≤ b.P i j
  rounding : ∀ i j l, l < 12 → E.Rounded i j l e
  cost : ∀ i j, residualCost e + E.tailCost i j ≤ b.L i j

theorem checked {b : Budget} {e : ℝ} (ch : E.Arithmetic b e) : E.Check b where
  start := ch.start
  coeff := ch.coeff
  spread := ch.spread
  diag := ch.diag
  off := ch.off
  bern := by
    intro i j l hl
    obtain ⟨w,hw,hc⟩ := ch.converted i j l hl
    exact round_bern hl hw hc
  loss := by
    intro i j
    apply le_trans _ (ch.cost i j)
    exact add_le_add (Finset.sum_le_sum fun l hl =>
      E.rounded_charge (ch.rounding i j l (Finset.mem_range.mp hl))) (E.tail_charge i j)

end Coefficients
end
end AGlob.Basin.Peak.Comparison

/-! The two coordinate systems share an affine part and a bilinear part.
The direct coordinate formulas agree with field.hpp, including at a
vanishing chart scale. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Chart where
  d : ℂ
  e : ℂ
  f : ℂ
  g : ℂ
  k : ℂ
  m : ℂ
  p : ℂ
  q : ℂ
  v : ℂ
  h : ℂ
  gain : ℂ
  scale : ℂ

namespace Chart
variable (c : Chart)

def form (x : CVec) := x 0 + c.k*x 1 + x 2 + c.m*x 3

def field (x : CVec) : CVec :=
  ![c.gain*x 0 - (c.p + c.scale*x 0)*c.form x,
    c.g*((c.v+c.scale*x 3)*x 0 + c.p*x 3) - (c.d+c.q+c.scale*x 2)*x 1 - c.q*x 2,
    c.e*(x 1-x 2),c.f*(x 1-x 3+c.h)]

def source : CVec := ![0,0,0,c.f*c.h]
def linear : CMat :=
  ![![c.gain-c.p,-c.k*c.p,-c.p,-c.m*c.p],
    ![c.g*c.v,-c.d-c.q,-c.q,c.g*c.p],
    ![0,c.e,-c.e,0],![0,c.f,0,-c.f]]
def bil (x y : CVec) : CVec :=
  ![-x 0*c.form y,c.g*x 0*y 3 - x 1*y 2,0,0]

def linJac (x : CVec) : CMat :=
  ![![-c.form x-x 0,-c.k*x 0,-x 0,-c.m*x 0],
    ![c.g*x 3,-x 2,-x 1,c.g*x 0],
    ![0,0,0,0],![0,0,0,0]]

def jac (x : CVec) (i j : Fin 4) := c.linear i j + c.scale*c.linJac x i j

theorem affine_bil (x : CVec) (i : Fin 4) :
    c.field x i = c.source i + applyC c.linear x i + c.scale*c.bil x x i := by
  fin_cases i <;>
    simp [field,source,linear,applyC,Fin.sum_univ_succ,bil,form] <;> ring

theorem jac_bil (x y : CVec) (i : Fin 4) :
    applyC (c.jac x) y i = applyC c.linear y i + c.scale*(c.bil x y i + c.bil y x i) := by
  fin_cases i <;>
    simp [jac,linear,linJac,applyC,Fin.sum_univ_succ,bil,form] <;> ring

theorem expansion (x z : CVec) (i : Fin 4) :
    c.field (x+z) i = c.field x i + applyC (c.jac x) z i + c.scale*c.bil z z i := by
  rw [jac_bil]
  fin_cases i <;>
    simp [field,linear,applyC,Fin.sum_univ_succ,bil,form] <;> ring

/-- The order-zero Jacobian in terms of physical coordinates. -/
def physicalJac (x : CVec) : CMat :=
  ![![1-c.form x-x 0,-c.k*x 0,-x 0,-c.m*x 0],
    ![c.g*x 3,-c.d-x 2,-x 1,c.g*x 0],![0,c.e,-c.e,0],![0,c.f,0,-c.f]]
def physical (x : CVec) : CVec :=
  ![c.p+c.scale*x 0,c.q+c.scale*x 1,c.q+c.scale*x 2,c.v+c.scale*x 3]

theorem jac_physical (x : CVec)
    (id : c.gain = 1 - (c.p + c.k*c.q + c.q + c.m*c.v)) :
    c.jac x = c.physicalJac (c.physical x) := by
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [jac,linear,linJac,physicalJac,physical,form,id] <;> ring

def formCap (u : Vec) := u 0 + ‖c.k‖*u 1 + u 2 + ‖c.m‖*u 3
def bilCap (u v : Vec) : Vec :=
  ![u 0*c.formCap v, ‖c.g‖*u 0*v 3 + u 1*v 2,0,0]

theorem form_bound {x : CVec} {u : Vec} (h : ∀ i, ‖x i‖ ≤ u i) :
    ‖c.form x‖ ≤ c.formCap u := by
  have a : ∀ (k : ℂ) (i : Fin 4), ‖k*x i‖ ≤ ‖k‖*u i :=
    fun k i => (norm_mul _ _).trans_le (mul_le_mul_of_nonneg_left (h i) (norm_nonneg k))
  exact (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans
    (add_le_add ((norm_add_le _ _).trans (add_le_add (h 0) (a c.k 1))) (h 2))) (a c.m 3))

theorem bil_bound {x y : CVec} {u v : Vec} (h : ∀ i, ‖x i‖ ≤ u i) (a : ∀ i, ‖y i‖ ≤ v i)
    (i : Fin 4) : ‖c.bil x y i‖ ≤ c.bilCap u v i := by
  have p := fun i => (norm_nonneg _).trans (h i)
  fin_cases i
  · change ‖-x 0*c.form y‖ ≤ u 0*c.formCap v
    rw [norm_mul,norm_neg]
    exact mul_le_mul (h 0) (c.form_bound a) (norm_nonneg _) (p 0)
  · change ‖c.g*x 0*y 3 - x 1*y 2‖ ≤ ‖c.g‖*u 0*v 3 + u 1*v 2
    apply (norm_sub_le _ _).trans
    simp only [norm_mul]
    exact add_le_add (mul_le_mul (mul_le_mul_of_nonneg_left (h 0) (norm_nonneg _)) (a 3)
      (norm_nonneg _) (mul_nonneg (norm_nonneg _) (p 0)))
      (mul_le_mul (h 1) (a 2) (norm_nonneg _) (p 1))
  · simp [bil,bilCap]
  · simp [bil,bilCap]

end Chart
end
end AGlob.Basin.Peak.Comparison

/-! Read the residual for both coordinate fields directly from their
finite time coefficients, without a power-series convergence assumption. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def path (n : ℕ) (X : ℕ → CVec) (t : ℝ) : CVec := fun i => poly n (fun j => X j i) t

theorem path_eq (n : ℕ) (X : ℕ → CVec) (t : ℝ) :
    path n X t = ∑ j ∈ Finset.range (n+1), (t:ℂ)^j • X j := by
  funext i
  simp only [path,poly,Finset.sum_apply,Pi.smul_apply,smul_eq_mul]
  exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

theorem linear_path (n : ℕ) (X : ℕ → CVec) (t : ℝ) (u : CVec → ℂ)
    (a : ∀ x y, u (x+y) = u x + u y) (m : ∀ (z : ℂ) x, u (z • x) = z*u x) :
    u (path n X t) = poly n (fun j => u (X j)) t := by
  let L : CVec →ₗ[ℂ] ℂ := ⟨⟨u,a⟩,m⟩
  change L (path n X t) = _
  rw [path_eq,map_sum]
  unfold poly
  apply Finset.sum_congr rfl
  intro j _
  rw [map_smul,smul_eq_mul,mul_comm]
  rfl

theorem poly_affine (n : ℕ) (a : ℕ → ℂ) (b r : ℂ) (t : ℝ) :
    poly n (fun j => (if j = 0 then b else 0) + r*a j) t = b + r*poly n a t := by
  simp [poly,add_mul,ite_mul,Finset.sum_add_distrib,Finset.mul_sum,mul_assoc]

theorem rectangle_scale (n : ℕ) (q : ℕ → ℕ → ℂ) (z : ℂ) (t : ℝ) :
    rectangle n n (fun i j => z*q i j) t = z*rectangle n n q t := by
  simp only [rectangle,Finset.mul_sum,mul_assoc]

namespace Chart
variable (c : Chart)

theorem bil_left (n : ℕ) (X : ℕ → CVec) (t : ℝ) (y : CVec) (i : Fin 4) :
    c.bil (path n X t) y i = poly n (fun j => c.bil (X j) y i) t := by
  apply linear_path n X t (fun x => c.bil x y i)
  · intro x z
    fin_cases i <;> simp [bil] <;> ring
  · intro r x
    fin_cases i <;> simp [bil] <;> ring

theorem bil_right (n : ℕ) (X : ℕ → CVec) (t : ℝ) (x : CVec) (i : Fin 4) :
    c.bil x (path n X t) i = poly n (fun j => c.bil x (X j) i) t := by
  apply linear_path n X t (fun y => c.bil x y i)
  · intro y z
    fin_cases i <;> simp [bil,form] <;> ring
  · intro r y
    fin_cases i <;> simp [bil,form] <;> ring

theorem bil_path (n : ℕ) (X : ℕ → CVec) (t : ℝ) (i : Fin 4) :
    c.bil (path n X t) (path n X t) i =
      rectangle n n (fun r s => c.bil (X r) (X s) i) t := by
  rw [bil_left]
  simp only [bil_right,poly,rectangle,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro r _
  apply Finset.sum_congr rfl
  intro s _
  rw [pow_add]
  ring

theorem lin_path (n : ℕ) (X : ℕ → CVec) (t : ℝ) (i : Fin 4) :
    applyC c.linear (path n X t) i = poly n (fun j => applyC c.linear (X j) i) t := by
  apply linear_path n X t (fun x => applyC c.linear x i)
  · intro x z
    simp [applyC,mul_add,Finset.sum_add_distrib]
  · intro z x
    simp only [applyC,Pi.smul_apply,smul_eq_mul,Finset.mul_sum]
    exact Finset.sum_congr rfl fun _ _ => mul_left_comm _ _ _

theorem linJac_path (n : ℕ) (X : ℕ → CVec) (t : ℝ) (i j : Fin 4) :
    c.linJac (path n X t) i j = poly n (fun r => c.linJac (X r) i j) t := by
  apply linear_path n X t (fun x => c.linJac x i j)
  · intro x y
    fin_cases i <;> fin_cases j <;> simp [linJac,form] <;> ring
  · intro r x
    fin_cases i <;> fin_cases j <;> simp [linJac,form] <;> ring

def jacCoeff (X : ℕ → CVec) (dt : ℂ) (l : ℕ) : CMat :=
  fun i j => (if l = 0 then dt*c.linear i j else 0) + (dt*c.scale)*c.linJac (X l) i j

def affCoeff (X : ℕ → CVec) (dt : ℂ) (i : Fin 4) :=
  fun l => (if l = 0 then dt*c.source i else 0) + dt*applyC c.linear (X l) i

def bilCoeff (X : ℕ → CVec) (dt : ℂ) (i : Fin 4) :=
  fun r s => dt*c.scale*c.bil (X r) (X s) i

theorem path_field (n : ℕ) (X : ℕ → CVec) (dt : ℂ) (t : ℝ) (i : Fin 4) :
    dt*c.field (path n X t) i =
      poly n (c.affCoeff X dt i) t + rectangle n n (c.bilCoeff X dt i) t := by
  rw [affine_bil,lin_path,bil_path]
  unfold affCoeff bilCoeff
  rw [poly_affine n (fun j => applyC c.linear (X j) i),
    rectangle_scale n (fun r s => c.bil (X r) (X s) i)]
  ring

theorem path_jac (n : ℕ) (X : ℕ → CVec) (dt : ℂ) (t : ℝ) (i j : Fin 4) :
    matSeries n (c.jacCoeff X dt) t i j = dt*c.jac (path n X t) i j := by
  unfold matSeries jacCoeff jac
  rw [poly_affine n (fun r => c.linJac (X r) i j),linJac_path]
  ring

end Chart
end
end AGlob.Basin.Peak.Comparison

/-! An explicit interface for verifying one integration step from the
finite coefficient checks. X is a proposed polynomial, not an exact flow. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def excursion (b : Budget) : Vec := fun i => b.head i + b.outer i
def polyRate (X : ℕ → CVec) (i : Fin 4) := diff (fun l => X l i)
def errorPath (X : ℕ → CVec) (y : ℝ → CVec) (s : ℝ) := y s - path 15 X s

def Solves (c : Chart) (dt : ℂ) (y : ℝ → CVec) (T : ℝ) : Prop :=
  ∀ t ∈ Icc 0 T, ∀ i, HasDerivWithinAt (fun s => y s i) (dt*c.field (y t) i) (Icc 0 T) t

structure Certificate (c : Chart) (dt : ℂ) (X : ℕ → CVec) (E : Coefficients) (b : Budget)
    (e : ℝ) : Prop where
  budget : b.Validated
  matrix : E.Arithmetic b e
  jac : E.J = c.jacCoeff X dt
  linear : ∀ i, loss 15 15 15 (c.affCoeff X dt i) (c.bilCoeff X dt i) (polyRate X i) +
    ‖c.affCoeff X dt i 15‖ ≤ b.defect i
  nonlinear : ‖dt*c.scale‖ ≤ b.u
  excursion_cost : ∀ i, c.bilCap (excursion b) (excursion b) i ≤ b.q i

namespace Certificate
variable {c : Chart} {dt : ℂ} {X : ℕ → CVec} {E : Coefficients} {b : Budget}
  {e T : ℝ} {y : ℝ → CVec} (v : Certificate c dt X E b e)
include v

theorem enclosed : E.frame.Encloses b := E.enclose (E.checked v.matrix)

theorem defect {t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) (i : Fin 4) :
    ‖dt*c.field (path 15 X t) i - lower 15 (polyRate X i) t‖ ≤ b.defect i := by
  rw [c.path_field]
  exact (bound_series ht).trans (v.linear i)

theorem matrix_action (t : ℝ) (z : CVec) (i : Fin 4) :
    applyC (E.frame.J t) z i = dt*applyC (c.jac (path 15 X t)) z i := by
  simp only [applyC,Coefficients.frame,v.jac,c.path_jac,mul_assoc,Finset.mul_sum]

theorem local_error (hT : T ∈ Icc (0:ℝ) 1) (d : Solves c dt y T) :
    LocalError E.frame b (errorPath X y) T where
  cont := fun i t ht => ((d t ht i).fun_sub
    (poly_deriv 15 (fun l => X l i) t).hasDerivWithinAt).continuousWithinAt
  deriv := by
    intro t ht inside i
    let x := path 15 X t
    let z := errorPath X y t
    let val := lower 15 (polyRate X i) t
    let r := dt*c.field x i - val
    let q := dt*c.scale*c.bil z z i
    have qcap : ‖c.bil z z i‖ ≤ b.q i :=
      (c.bil_bound (u:=excursion b) (v:=excursion b) inside inside i).trans (v.excursion_cost i)
    have small : ‖q‖ ≤ b.u*b.q i := (norm_mul _ _).trans_le
      (mul_le_mul v.nonlinear qcap (norm_nonneg _) v.budget.pu)
    have rem : ‖r‖ ≤ b.defect i := v.defect ⟨ht.1,ht.2.trans hT.2⟩ i
    refine ⟨r+q,(norm_add_le _ _).trans (add_le_add rem small),?_⟩
    have yz : y t = x+z := (add_sub_cancel _ _).symm
    have eq : applyC (E.frame.J t) z i + (r+q) = dt*c.field (y t) i - val := by
      rw [v.matrix_action,yz,c.expansion]
      unfold r q x
      ring
    change HasDerivWithinAt (fun s => y s i - path 15 X s i)
      (applyC (E.frame.J t) z i + (r+q)) (Icc 0 T) t
    rw [eq]
    exact (d t ht i).fun_sub (poly_deriv 15 (fun l => X l i) t).hasDerivWithinAt

theorem every_prefix (hT : T ∈ Icc (0:ℝ) 1) (d : Solves c dt y T)
    (h : ∀ i, ‖y 0 i-X 0 i‖ ≤ b.input i) :
    ∀ t ∈ Icc 0 T, ∀ i, ‖y t i - path 15 X t i‖ ≤ b.head i + b.radius i := by
  refine state_bound v.budget v.enclosed hT (v.local_error hT d) ?_
  simpa only [errorPath,Pi.sub_apply,path,poly_zero] using h

/-- All rounding on carried columns is localized to four products per
column per coordinate. The hull preserves the same disc parameters. -/
theorem one_step {ι : Type} [Fintype ι] {V W : ι → Vec} {out : Vec}
    (d : Solves c dt y 1) (h : hull V (y 0-X 0)) (cv : ∀ j, width V j ≤ b.input j)
    (roundoff : ∀ j i, ∃ p : Fin 4 → ℝ, (∀ k, |E.endpoint i k*V j k-p k| ≤ e) ∧ W j i = ∑ k, p k)
    (charge : ∀ i, b.radius i + Fintype.card ι * (4*e) ≤ out i) :
    hull (Sum.elim W (box out)) (y 1 - ∑ l ∈ Finset.range 16, X l) := by
  have init : hull V (errorPath X y 0) := by
    have f : path 15 X 0 = X 0 := funext fun _ => poly_zero 15 _
    rwa [errorPath,f]
  have final : errorPath X y 1 = y 1 - ∑ l ∈ Finset.range 16, X l := by
    funext i
    simp only [errorPath,Pi.sub_apply,path,poly_one,Finset.sum_apply]
  rw [←final]
  apply propagate v.budget v.enclosed (v.local_error (right_mem_Icc.mpr zero_le_one) d)
    init cv E.endpoint_eq _ charge
  intro j i
  obtain ⟨p,hp,equal⟩ := roundoff j i
  rw [equal]
  exact sum4_error hp

end Certificate
end
end AGlob.Basin.Peak.Comparison

/-! An existence argument for a complex polynomial field on a full
integration step. A radial cutoff is used only to construct a path. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
open scoped NNReal

def ramp (M : ℝ) (x : CVec) := min (max (M+1-‖x‖) 0) 1
def clip (M : ℝ) (x : CVec) := ramp M x • x

theorem ramp_norm (M : ℝ) (x : CVec) : ‖ramp M x‖ ≤ 1 := by
  have pos : 0 ≤ ramp M x := le_min (le_max_right _ _) zero_le_one
  rw [Real.norm_of_nonneg pos]
  exact min_le_right _ _

theorem ramp_lip (M : ℝ) : LipschitzWith 1 (ramp M) := by
  simpa only [zero_add,ramp] using!
    ((((LipschitzWith.const (α:=CVec) (M+1)).sub lipschitzWith_one_norm).max_const 0).min_const 1)

theorem clip_eq {M : ℝ} {x : CVec} (h : ‖x‖ ≤ M) : clip M x = x := by
  have one : 1 ≤ max (M+1-‖x‖) 0 := le_max_of_le_left (by linarith)
  rw [clip,ramp,min_eq_right one,one_smul]

theorem clip_small {M : ℝ} (p : 0 ≤ M) (x : CVec) : clip M x ∈ closedBall 0 (M+1) := by
  rw [mem_closedBall_zero_iff,clip,norm_smul]
  rcases le_total ‖x‖ (M+1) with lo|hi
  · exact (mul_le_of_le_one_left (norm_nonneg _) (ramp_norm M x)).trans lo
  · rw [ramp,max_eq_right (sub_nonpos.mpr hi),min_eq_left zero_le_one,norm_zero,zero_mul]
    exact add_nonneg p zero_le_one

theorem clip_lip (M : ℝ) (a : ℝ≥0) :
    LipschitzOnWith (1+a) (clip M) (closedBall 0 a) := by
  apply LipschitzOnWith.of_dist_le_mul
  intro x _ y hy
  have diff : dist (ramp M x) (ramp M y) ≤ dist x y := by simpa using (ramp_lip M).dist_le_mul x y
  have hu : ‖y‖ ≤ a := mem_closedBall_zero_iff.mp hy
  rw [dist_eq_norm] at diff
  have eq : clip M x - clip M y = ramp M x • (x-y) + (ramp M x-ramp M y) • y := by
    rw [clip,clip,smul_sub,sub_smul,sub_add_sub_cancel]
  rw [dist_eq_norm (clip M x),eq,NNReal.coe_add,NNReal.coe_one,add_mul,one_mul,mul_comm (a:ℝ)]
  apply (norm_add_le _ _).trans
  rw [norm_smul,norm_smul]
  exact add_le_add ((mul_le_of_le_one_left (norm_nonneg _) (ramp_norm M x)).trans_eq
    (dist_eq_norm _ _).symm) (mul_le_mul diff hu (norm_nonneg _) dist_nonneg)

/-- Picard–Lindelöf on a sufficiently large ball for the cut-off field. -/
theorem clipped_exists {F : CVec → CVec} (hf : ContDiff ℝ 1 F) {M : ℝ} (p : 0 ≤ M)
    (x : CVec) : ∃ y : ℝ → CVec, y 0 = x ∧ ∀ t ∈ Icc (0:ℝ) 1,
      HasDerivWithinAt y (F (clip M (y t))) (Icc 0 1) t := by
  have compact := isCompact_closedBall (0:CVec) (M+1)
  obtain ⟨K,hK⟩ := hf.contDiffOn.exists_lipschitzOnWith one_ne_zero (convex_closedBall _ _) compact
  obtain ⟨B,hB⟩ := compact.exists_bound_of_continuousOn hf.continuous.continuousOn
  let L : ℝ≥0 := ⟨max B 0,le_max_right _ _⟩
  let r : ℝ≥0 := ⟨‖x‖,norm_nonneg _⟩
  let t0 : Icc (0:ℝ) 1 := ⟨0,left_mem_Icc.mpr zero_le_one⟩
  have H : IsPicardLindelof (fun _ z => F (clip M z)) t0 (0:CVec) (L+r) r L (K*(1+(L+r))) := {
    lipschitzOnWith := fun _ _ => hK.comp (clip_lip M (L+r)) (fun z _ => clip_small p z)
    continuousOn := fun _ _ => continuousOn_const
    norm_le := fun _ _ z _ => (hB _ (clip_small p z)).trans (le_max_left _ _)
    mul_max_le := by
      change (L:ℝ)*max (1-0) (0-0) ≤ ((L+r:ℝ≥0):ℝ) - (r:ℝ)
      simp
  }
  exact H.exists_eq_forall_mem_Icc_hasDerivWithinAt (x:=x) (mem_closedBall_zero_iff.mpr le_rfl)

end
end AGlob.Basin.Peak.Comparison

/-! Remove the cutoff by the prefix estimate. The boundedness needed
for continuation is proved for any solution, up to every earlier time. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
open scoped NNReal

def Run (F : CVec → CVec) (y : ℝ → CVec) (T : ℝ) :=
  ∀ t ∈ Icc 0 T, HasDerivWithinAt y (F (y t)) (Icc 0 T) t

variable {F : CVec → CVec} {x : CVec} {T : ℝ} {y z : ℝ → CVec}

theorem Run.cont (h : Run F y T) : ContinuousOn y (Icc 0 T) :=
  fun t ht => (h t ht).continuousWithinAt

theorem Run.right (h : Run F y T) {t : ℝ} (ht : t ∈ Ico 0 T) :
    HasDerivWithinAt y (F (y t)) (Ici t) t := by
  apply (h t ⟨ht.1,ht.2.le⟩).mono_of_mem_nhdsWithin
  exact mem_nhdsWithin_iff_exists_mem_nhds_inter.mpr
    ⟨Iio T,Iio_mem_nhds ht.2,fun _ a => ⟨ht.1.trans a.2,le_of_lt a.1⟩⟩

theorem Run.unique (h : Run F y T) (d : Run F z T) (c : ContDiff ℝ 1 F) (e : y 0 = z 0) :
    EqOn y z (Icc 0 T) := by
  obtain ⟨a,ha⟩ := isCompact_Icc.exists_bound_of_continuousOn h.cont
  obtain ⟨b,hb⟩ := isCompact_Icc.exists_bound_of_continuousOn d.cont
  let S := closedBall (0:CVec) (max a b)
  obtain ⟨K,hK⟩ := c.contDiffOn.exists_lipschitzOnWith one_ne_zero (convex_closedBall _ _)
    (isCompact_closedBall (0:CVec) (max a b))
  exact ODE_solution_unique_of_mem_Icc_right (v:=fun _ => F) (s:=fun _ => S)
    (fun _ _ => hK) h.cont (fun _ ht => h.right ht)
    (fun t ht => mem_closedBall_zero_iff.mpr ((ha t ⟨ht.1,ht.2.le⟩).trans (le_max_left _ _)))
    d.cont (fun _ ht => d.right ht)
    (fun t ht => mem_closedBall_zero_iff.mpr ((hb t ⟨ht.1,ht.2.le⟩).trans (le_max_right _ _))) e

theorem run_exists (hf : ContDiff ℝ 1 F) {M : ℝ} (hx : ‖x‖ < M)
    (bound : ∀ T ∈ Icc (0:ℝ) 1, ∀ y, y 0 = x → Run F y T → ‖y T‖ < M) :
    ∃ y, y 0 = x ∧ Run F y 1 := by
  obtain ⟨y,zero,hy⟩ := clipped_exists hf ((norm_nonneg x).trans hx.le) x
  have cont : ContinuousOn y (Icc (0:ℝ) 1) := fun t ht => (hy t ht).continuousWithinAt
  have strict : ∀ t ∈ Icc (0:ℝ) 1, ‖y t‖ < M := by
    intro t ht
    by_contra! over
    have init : ‖y 0‖ < M := zero.symm ▸ hx
    obtain ⟨u,hu,⟨_,bad⟩,box⟩ := first_contact (w:=fun s _ => ‖y s‖) (b:=fun _ => M)
      (fun _ => cont.norm) (fun _ => init) ⟨t,ht,0,over⟩
    apply bad.not_gt
    apply bound u hu y zero
    intro r hr
    have incl : Icc (0:ℝ) u ⊆ Icc (0:ℝ) 1 := Icc_subset_Icc_right hu.2
    have d := (hy r (incl hr)).mono incl
    rw [clip_eq (box r hr 0)] at d
    exact d
  refine ⟨y,zero,fun t ht => ?_⟩
  simpa only [clip_eq (strict t ht).le] using hy t ht

def velocity (c : Chart) (dt : ℂ) (x : CVec) : CVec := fun i => dt*c.field x i

theorem velocity_smooth (c : Chart) (dt : ℂ) : ContDiff ℝ 1 (velocity c dt) := by
  apply contDiff_pi.mpr
  intro i
  fin_cases i <;> simp [velocity,Chart.field,Chart.form] <;> fun_prop

theorem runs_iff {c : Chart} {dt : ℂ} : Run (velocity c dt) y T ↔ Solves c dt y T :=
  ⟨fun h t ht => hasDerivWithinAt_pi.mp (h t ht),fun h t ht => hasDerivWithinAt_pi.mpr (h t ht)⟩

theorem Solves.unique {c : Chart} {dt : ℂ} (h : Solves c dt y T)
    (d : Solves c dt z T) (e : y 0 = z 0) : EqOn y z (Icc 0 T) :=
  (runs_iff.mpr h).unique (runs_iff.mpr d) (velocity_smooth c dt) e

theorem path_cont (n : ℕ) (X : ℕ → CVec) : Continuous (path n X) :=
  continuous_pi fun i => continuous_iff_continuousAt.mpr fun t =>
    (poly_deriv n (fun l => X l i) t).continuousAt

theorem vec_le (u : Vec) (i : Fin 4) : u i ≤ ‖u‖ :=
  (le_abs_self _).trans ((Real.norm_eq_abs _).symm.trans_le (norm_le_pi_norm u i))

theorem Certificate.exists_solution {c : Chart} {dt : ℂ} {X : ℕ → CVec} {E : Coefficients}
    {b : Budget} {e : ℝ} (v : Certificate c dt X E b e)
    (init : ∀ i, ‖x i-X 0 i‖ ≤ b.input i) : ∃ y, y 0 = x ∧ Solves c dt y 1 := by
  obtain ⟨B,hB⟩ := (isCompact_Icc (a:=(0:ℝ)) (b:=1)).exists_bound_of_continuousOn
    (path_cont 15 X).continuousOn
  let M := max ‖x‖ (B + ‖b.head‖ + ‖b.radius‖) + 1
  have start : ‖x‖ < M := lt_add_of_le_of_pos (le_max_left _ _) zero_lt_one
  have endpt : ∀ t ∈ Icc (0:ℝ) 1, ∀ y, y 0 = x → Run (velocity c dt) y t → ‖y t‖ < M := by
    intro t ht y eq d
    have er := v.every_prefix ht (runs_iff.mp d) (by rwa [eq]) t (right_mem_Icc.mpr ht.1)
    apply (pi_norm_lt_iff ((norm_nonneg _).trans_lt start)).mpr
    intro i
    have p := (norm_le_pi_norm _ i).trans (hB t ht)
    have mid : ‖y t i‖ ≤ b.head i + b.radius i + B :=
      (norm_le_norm_sub_add _ _).trans (add_le_add (er i) p)
    have upper : B + ‖b.head‖ + ‖b.radius‖ < M :=
      lt_add_of_le_of_pos (le_max_right _ _) zero_lt_one
    linarith only [mid,vec_le b.head i,vec_le b.radius i,upper]
  obtain ⟨u,hu,d⟩ := run_exists (velocity_smooth c dt) start endpt
  exact ⟨u,hu,runs_iff.mp d⟩

end
end AGlob.Basin.Peak.Comparison

/-! Correctness of one certified step for every element of the input
set. Composition propagates an entire flight, including time corrections. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def region {ι : Type} [Fintype ι] (x : CVec) (V : ι → Vec) :=
  {z : CVec | hull V (z-x)}

def Goes (c : Chart) (dt : ℂ) (A B : Set CVec) : Prop :=
  ∀ x ∈ A, ∃ y : ℝ → CVec, y 0 = x ∧ Solves c dt y 1 ∧ y 1 ∈ B

variable {c : Chart} {dt : ℂ} {X : ℕ → CVec} {E : Coefficients}
  {b : Budget} {e : ℝ} {x : CVec} {A B : Set CVec} {y : ℝ → CVec}

theorem Goes.maps (g : Goes c dt A B) (d : Solves c dt y 1) (h : y 0 ∈ A) :
    y 1 ∈ B := by
  obtain ⟨z,init,dz,fin⟩ := g (y 0) h
  have eq := dz.unique d init (right_mem_Icc.mpr zero_le_one)
  exact eq ▸ fin

/-- All hypotheses concern finite matrices, coefficient arrays or real
rounding inequalities. The conclusion constructs the exact complex path. -/
theorem Certificate.integrate {ι : Type} [Fintype ι] {V W : ι → Vec} {out : Vec}
    (v : Certificate c dt X E b e) (cv : ∀ j, width V j ≤ b.input j)
    (roundoff : ∀ j i, ∃ p : Fin 4 → ℝ, (∀ k, |E.endpoint i k*V j k-p k| ≤ e) ∧ W j i = ∑ k, p k)
    (charge : ∀ i, b.radius i + Fintype.card ι * (4*e) ≤ out i) :
    Goes c dt (region (X 0) V) (region (∑ l ∈ Finset.range 16, X l) (Sum.elim W (box out))) := by
  intro u hu
  change hull V (u-X 0) at hu
  obtain ⟨z,init,d⟩ := v.exists_solution (x:=u) (fun j => (hu.width_bound j).trans (cv j))
  exact ⟨z,init,d,v.one_step d (by rwa [init]) cv roundoff charge⟩

def Forward (c : Chart) (y : ℝ → CVec) :=
  ∀ t : ℝ, 0 ≤ t → ∀ i, HasDerivWithinAt (fun s => y s i) (c.field (y t) i) (Ici 0) t

theorem Forward.segment {t h : ℝ} (d : Forward c y) (start : 0 ≤ t) (stop : 0 ≤ t+h) :
    Solves c (h:ℂ) (fun s => y (t+h*s)) 1 := by
  have incl : MapsTo (fun s => t+h*s) (Icc (0:ℝ) 1) (Ici 0) := by
    intro s hs
    change 0 ≤ t+h*s
    linarith only [mul_nonneg (sub_nonneg.mpr hs.2) start,mul_nonneg hs.1 stop]
  intro s hs i
  have dh : HasDerivAt (fun r : ℝ => t+h*r) h s := by
    simpa using ((hasDerivAt_id' s).const_mul h).const_add t
  exact ((d _ (incl hs) i).scomp s dh.hasDerivWithinAt incl).congr_deriv Complex.real_smul

/-- Finite succession of real steps. The increments may change sign.
Every intermediate time, including the last, must stay nonnegative. -/
inductive Route (c : Chart) (A : Set CVec) : ℝ → Set CVec → Prop where
  | start : Route c A 0 A
  | next {t h : ℝ} {B D : Set CVec} :
      Route c A t B → 0 ≤ t+h → Goes c (h:ℂ) B D → Route c A (t+h) D

theorem Route.sound {t : ℝ} (g : Route c A t B) (d : Forward c y) (h : y 0 ∈ A) :
    0 ≤ t ∧ y t ∈ B := by
  induction g with
  | start => exact ⟨le_rfl,h⟩
  | @next t k B D _ pos a ih =>
    have init : y (t+k*0) ∈ B := by simpa using ih.2
    exact ⟨pos,by simpa using a.maps (d.segment ih.1 pos) init⟩

end
end AGlob.Basin.Peak.Comparison

#print axioms AGlob.Basin.Peak.Comparison.weight_deriv
#print axioms AGlob.Basin.Peak.Comparison.weight_step
#print axioms AGlob.Basin.Peak.Comparison.tail_step
#print axioms AGlob.Basin.Peak.Comparison.envelope
#print axioms AGlob.Basin.Peak.Comparison.compare
#print axioms AGlob.Basin.Peak.Comparison.bootstrap
#print axioms AGlob.Basin.Peak.Comparison.step
#print axioms AGlob.Basin.Peak.Comparison.inside
#print axioms AGlob.Basin.Peak.Comparison.box_hull
#print axioms AGlob.Basin.Peak.Comparison.move
#print axioms AGlob.Basin.Peak.Comparison.split
#print axioms AGlob.Basin.Peak.Comparison.state_bound
#print axioms AGlob.Basin.Peak.Comparison.propagate
#print axioms AGlob.Basin.Peak.Comparison.convex_bound
#print axioms AGlob.Basin.Peak.Comparison.round_bern
#print axioms AGlob.Basin.Peak.Comparison.poly_deriv
#print axioms AGlob.Basin.Peak.Comparison.rectangle_split
#print axioms AGlob.Basin.Peak.Comparison.bound_series
#print axioms AGlob.Basin.Peak.Comparison.bound_fundamental
#print axioms AGlob.Basin.Peak.Comparison.diag_bound
#print axioms AGlob.Basin.Peak.Comparison.Coefficients.endpoint_eq
#print axioms AGlob.Basin.Peak.Comparison.Coefficients.enclose
#print axioms AGlob.Basin.Peak.Comparison.Coefficients.checked
#print axioms AGlob.Basin.Peak.Comparison.Chart.expansion
#print axioms AGlob.Basin.Peak.Comparison.Chart.jac_physical
#print axioms AGlob.Basin.Peak.Comparison.Chart.bil_bound
#print axioms AGlob.Basin.Peak.Comparison.Chart.path_field
#print axioms AGlob.Basin.Peak.Comparison.Chart.path_jac
#print axioms AGlob.Basin.Peak.Comparison.Certificate.every_prefix
#print axioms AGlob.Basin.Peak.Comparison.Certificate.one_step
#print axioms AGlob.Basin.Peak.Comparison.clipped_exists
#print axioms AGlob.Basin.Peak.Comparison.Solves.unique
#print axioms AGlob.Basin.Peak.Comparison.Certificate.exists_solution
#print axioms AGlob.Basin.Peak.Comparison.Certificate.integrate
#print axioms AGlob.Basin.Peak.Comparison.Route.sound
```

### File `AASAnalytic`

```lean
/-
Holomorphic dependence and complex time discs for the AAS system.
By @0thomas with Codex (GPT-6). This extends AASFlow.

Analytic.Flight.image proves holomorphic dependence of certified flights
by uniform convergence of Euler approximants. TimeTube.enclose proves
the local continuation bound from a strict velocity inequality. TimeTube.ode,
.event_deriv and .slope_deriv give the derivatives of the complex extension.
This is a soundness proof. It does not evaluate the certificates.
-/
import AASFlow
import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Analysis.Complex.CauchyIntegral
import Mathlib.Analysis.Calculus.Deriv.Star

set_option format.width 180

/-! Euler approximation is used only to prove analytic dependence of
the exact solution. No Euler step is required in the numerical checker. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace Analytic
variable {F : CVec → CVec} {y : ℝ → CVec} {B L M s t : ℝ}

structure Controls (F : CVec → CVec) (y : ℝ → CVec) (M B L : ℝ) : Prop where
  lipschitz : ∀ a b, ‖a‖ ≤ M+1 → ‖b‖ ≤ M+1 → dist (F a) (F b) ≤ L*dist a b
  speed : ∀ t ∈ Icc (0:ℝ) 1, ‖F (y t)‖ ≤ B
  cap : ∀ t ∈ Icc (0:ℝ) 1, ‖y t‖ ≤ M
  lower : 0 ≤ L
  nonneg : 0 ≤ B

theorem travel (d : Run F y 1) (c : Controls F y M B L)
    (hs : 0 ≤ s) (st : s ≤ t) (ht : t ≤ 1) : dist (y t) (y s) ≤ B*(t-s) := by
  have v := (convex_Icc (0:ℝ) 1).norm_image_sub_le_of_norm_hasDerivWithin_le d c.speed
    (show s ∈ Icc (0:ℝ) 1 from ⟨hs,st.trans ht⟩) (show t ∈ Icc (0:ℝ) 1 from ⟨hs.trans st,ht⟩)
  rwa [dist_eq_norm,← Real.norm_of_nonneg (sub_nonneg.mpr st)]

theorem defect (d : Run F y 1) (c : Controls F y M B L)
    (hs : 0 ≤ s) (st : s ≤ t) (ht : t ≤ 1) :
    dist (y t) (y s + (t-s) • F (y s)) ≤ L*B*(t-s)^2 := by
  have sub : Icc s t ⊆ Icc (0:ℝ) 1 := Icc_subset_Icc hs ht
  let g (r : ℝ) := y r - (r-s) • F (y s)
  have dg : ∀ r ∈ Icc s t, HasDerivWithinAt g (F (y r)-F (y s)) (Icc s t) r := by
    intro r hr
    have slope := (((hasDerivAt_id' r).sub_const s).smul_const (F (y s))).hasDerivWithinAt
      (s:=Icc s t)
    rw [one_smul] at slope
    exact ((d r (sub hr)).mono sub).fun_sub slope
  have cap (r) (hr : r ∈ Icc s t) : ‖y r‖ ≤ M+1 := (c.cap r (sub hr)).trans (by linarith)
  have bd : ∀ r ∈ Icc s t, ‖F (y r)-F (y s)‖ ≤ L*(B*(t-s)) := by
    intro r hr
    rw [←dist_eq_norm]
    have v := travel d c hs hr.1 (hr.2.trans ht)
    exact (c.lipschitz _ _ (cap r hr) (cap s (left_mem_Icc.mpr st))).trans
      (mul_le_mul_of_nonneg_left (v.trans (mul_le_mul_of_nonneg_left
        (sub_le_sub hr.2 le_rfl) c.nonneg)) c.lower)
  have err := (convex_Icc s t).norm_image_sub_le_of_norm_hasDerivWithin_le dg bd
    (left_mem_Icc.mpr st) (right_mem_Icc.mpr st)
  have eq : g t - g s = y t - (y s + (t-s) • F (y s)) := by
    simp only [g,sub_self,zero_smul,sub_zero]
    rw [sub_sub,add_comm]
  rw [eq,Real.norm_of_nonneg (sub_nonneg.mpr st)] at err
  rw [dist_eq_norm]
  exact err.trans_eq (by ring)

def iterate (F : CVec → CVec) (x : CVec) (h : ℝ) : ℕ → CVec
  | 0 => x
  | n+1 => let u := iterate F x h n; u + h • F u

theorem single (d : Run F y 1) (c : Controls F y M B L)
    {h : ℝ} (p : 0 ≤ h) (hs : 0 ≤ s) (ht : s+h ≤ 1) {u : CVec}
    (hu : dist (y s) u ≤ 1) :
    dist (y (s+h)) (u + h • F u) + B*h ≤ (L*h+1)*(dist (y s) u+B*h) := by
  have wy := c.cap s ⟨hs,by linarith⟩
  have cap : ‖u‖ ≤ M+1 := by
    have a := norm_le_norm_sub_add u (y s)
    rw [dist_comm,dist_eq_norm] at hu
    linarith only [a,wy,hu]
  have lip := c.lipschitz (y s) u (by linarith) cap
  have delta := defect d c hs (le_add_of_nonneg_right p) ht
  rw [add_sub_cancel_left] at delta
  have approx := dist_add_add_le (y s) (h • F (y s)) u (h • F u)
  rw [dist_smul₀,Real.norm_of_nonneg p] at approx
  have all := (dist_triangle _ _ _).trans (add_le_add delta approx)
  linarith only [all,mul_le_mul_of_nonneg_left lip p]

end Analytic
end
end AGlob.Basin.Peak.Comparison

/-! An error bound small enough to keep all Euler approximants inside
one common compact set. It tends to zero uniformly in the parameters. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace Analytic
variable {F : CVec → CVec} {y : ℝ → CVec} {B L M h : ℝ}

theorem iterate_bound (d : Run F y 1) (c : Controls F y M B L)
    (p : 0 ≤ h) (small : Real.exp L*(B*h) ≤ 1) (n : ℕ) (hn : (n:ℝ)*h ≤ 1) :
    dist (y (n*h)) (iterate F (y 0) h n) + B*h ≤ Real.exp (L*(n*h))*(B*h) := by
  have ph := mul_nonneg c.nonneg p
  induction n with
  | zero => simp [iterate]
  | succ n ih =>
    rw [Nat.cast_succ,add_mul,one_mul] at hn ⊢
    have le : n*h ≤ 1 := (le_add_of_nonneg_right p).trans hn
    have prev := ih le
    have ok : dist (y (n*h)) (iterate F (y 0) h n) ≤ 1 := by
      have u := Real.exp_monotone (mul_le_of_le_one_right c.lower le)
      exact ((le_add_of_nonneg_right ph).trans prev).trans ((mul_le_mul_of_nonneg_right u ph).trans small)
    rw [iterate]
    apply (single d c p (mul_nonneg (Nat.cast_nonneg _) p) hn ok).trans
    have ex := mul_le_mul (Real.add_one_le_exp (L*h)) prev
      (add_nonneg dist_nonneg ph) (Real.exp_pos _).le
    apply ex.trans_eq
    rw [mul_add L,mul_comm (Real.exp (L*h)),Real.exp_add]
    ring

def mesh (n : ℕ) : ℝ := 1 / (n+1:ℝ)
theorem mesh_pos (n : ℕ) : 0 < mesh n := by unfold mesh; positivity
theorem mesh_end (n : ℕ) : ((n+1:ℕ):ℝ)*mesh n = 1 := by
  rw [mesh,Nat.cast_succ,mul_one_div,div_self (by positivity)]
theorem mesh_zero : Tendsto mesh atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat

def approx (F : ℂ → CVec → CVec) (x : ℂ → CVec) (n : ℕ) (z : ℂ) :=
  iterate (F z) (x z) (mesh n) (n+1)

variable {G : ℂ → CVec → CVec} {x : ℂ → CVec} {u : ℂ → ℝ → CVec} {S : Set ℂ}

theorem approximate (init : ∀ z ∈ S, u z 0 = x z)
    (d : ∀ z ∈ S, Run (G z) (u z) 1) (c : ∀ z ∈ S, Controls (G z) (u z) M B L) :
    TendstoUniformlyOn (approx G x) (fun z => u z 1) atTop S := by
  refine Metric.tendstoUniformlyOn_iff.mpr ?_
  intro ε he
  have e : Tendsto (fun n => Real.exp L*(B*mesh n)) atTop (𝓝 0) := by
    simpa only [mul_zero] using (mesh_zero.const_mul B).const_mul (Real.exp L)
  filter_upwards [e.eventually (gt_mem_nhds (lt_min zero_lt_one he))] with n hn z hz
  have v := iterate_bound (d z hz) (c z hz) (mesh_pos n).le
    (hn.le.trans (min_le_left _ _)) (n+1) (mesh_end n).le
  rw [mesh_end,mul_one,init z hz] at v
  exact ((le_add_of_nonneg_right (mul_nonneg (c z hz).nonneg (mesh_pos n).le)).trans v).trans_lt
    (hn.trans_le (min_le_right _ _))

/-- The holomorphic velocity may vary with complex parameters on any
line. It need only preserve the class of holomorphic input functions. -/
theorem analytic_end {a : ℂ} {r : ℝ}
    (hx : DiffContOnCl ℂ x (ball a r))
    (hG : ∀ v, DiffContOnCl ℂ v (ball a r) → DiffContOnCl ℂ (fun z => G z (v z)) (ball a r))
    (init : ∀ z ∈ closedBall a r, u z 0 = x z)
    (d : ∀ z ∈ closedBall a r, Run (G z) (u z) 1)
    (c : ∀ z ∈ closedBall a r, Controls (G z) (u z) M B L) :
    DiffContOnCl ℂ (fun z => u z 1) (ball a r) := by
  have it : ∀ h : ℝ, ∀ n : ℕ, DiffContOnCl ℂ (fun z => iterate (G z) (x z) h n) (ball a r) := by
    intro step n
    induction n with
    | zero => exact hx
    | succ n ih =>
      have q := (diffContOnCl_const (c:=(step:ℂ))).smul (hG _ ih)
      have conv : ∀ v : CVec, step • v = (step:ℂ) • v := by
        intro v
        funext i
        simp only [Pi.smul_apply,Complex.real_smul,smul_eq_mul]
      simp only [iterate,conv]
      exact ih.add q
  have reg : ∀ n, DiffContOnCl ℂ (approx G x n) (ball a r) := fun n => it (mesh n) (n+1)
  have lim := approximate init d c
  have der := (lim.mono ball_subset_closedBall).tendstoLocallyUniformlyOn.differentiableOn
    (Eventually.of_forall fun n => (reg n).differentiableOn) isOpen_ball
  have con := lim.continuousOn (Eventually.frequently
    (Eventually.of_forall fun n => (reg n).continuousOn_ball))
  exact DiffContOnCl.mk_ball der con

end Analytic
end
end AGlob.Basin.Peak.Comparison

/-! Holomorphic dependence on the chart, step length and starting value
on each complex line, including continuity on its closed disc. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace Analytic
abbrev Params := Fin 13 → ℂ

def pack (c : Chart) (dt : ℂ) : Params :=
  ![c.d,c.e,c.f,c.g,c.k,c.m,c.p,c.q,c.v,c.h,c.gain,c.scale,dt]
def unpack (p : Params) : Chart :=
  ⟨p 0,p 1,p 2,p 3,p 4,p 5,p 6,p 7,p 8,p 9,p 10,p 11⟩
def joint (p : Params × CVec) := velocity (unpack p.1) (p.1 12) p.2

theorem packed (c : Chart) (dt : ℂ) (x : CVec) : joint (pack c dt,x) = velocity c dt x := rfl
theorem joint_smooth : ContDiff ℝ 1 joint := by
  apply contDiff_pi.mpr
  intro i
  fin_cases i <;> simp [joint,unpack,velocity,Chart.field,Chart.form] <;> fun_prop
theorem joint_analytic : Differentiable ℂ joint := by
  apply differentiable_pi.mpr
  intro i
  fin_cases i <;> simp [joint,unpack,velocity,Chart.field,Chart.form] <;> fun_prop

variable {a : ℂ} {r M : ℝ} {S : Set ℂ} {c : ℂ → Chart} {dt : ℂ → ℂ}
  {x : ℂ → CVec} {u : ℂ → ℝ → CVec}

def Regular (c : ℂ → Chart) (dt : ℂ → ℂ) (S : Set ℂ) :=
  DiffContOnCl ℂ (fun z => pack (c z) (dt z)) S

theorem Regular.velocity {v : ℂ → CVec} (hp : Regular c dt S) (hv : DiffContOnCl ℂ v S) :
    DiffContOnCl ℂ (fun z => Comparison.velocity (c z) (dt z) (v z)) S := by
  have pair : DiffContOnCl ℂ (fun z => (pack (c z) (dt z),v z)) S :=
    ⟨hp.1.prodMk hv.1,hp.2.prodMk hv.2⟩
  exact joint_analytic.comp_diffContOnCl pair

theorem compact_controls (hp : Regular c dt (ball a r))
    (cap : ∀ z ∈ closedBall a r, ∀ t ∈ Icc (0:ℝ) 1, ‖u z t‖ ≤ M) :
    ∃ B L : ℝ, ∀ z ∈ closedBall a r, Controls (velocity (c z) (dt z)) (u z) M B L := by
  have h : DiffContOnCl ℂ (fun z => pack (c z) (dt z)) (ball a r) := hp
  obtain ⟨P,hP⟩ := (isCompact_closedBall _ _).exists_bound_of_continuousOn h.continuousOn_ball
  let R := max P (M+1)
  have comp := isCompact_closedBall (0 : Params × CVec) R
  obtain ⟨K,hK⟩ := joint_smooth.contDiffOn.exists_lipschitzOnWith one_ne_zero (convex_closedBall _ _) comp
  obtain ⟨B,hB⟩ := comp.exists_bound_of_continuousOn joint_smooth.continuous.continuousOn
  refine ⟨max B 0,K,?_⟩
  intro z hz
  let p := pack (c z) (dt z)
  have mem : ∀ v : CVec, ‖v‖ ≤ M+1 → (p,v) ∈ closedBall (0 : Params × CVec) R := by
    intro v hv
    exact mem_closedBall_zero_iff.mpr (max_le_max (hP z hz) hv)
  refine ⟨?_,?_,cap z hz,K.coe_nonneg,le_max_right _ _⟩
  · intro v w hv hw
    have d := hK.dist_le_mul _ (mem v hv) _ (mem w hw)
    have e : dist (p,v) (p,w) = dist v w := by simp [Prod.dist_eq,dist_nonneg]
    rw [e] at d
    exact d
  · intro t ht
    exact (hB _ (mem _ ((cap z hz t ht).trans (by linarith)))).trans (le_max_left _ _)

/-- Only uniform boundedness of the family of solutions is needed:
smoothness of the joint polynomial supplies the two uniform constants. -/
theorem regular_end (hp : Regular c dt (ball a r))
    (hx : DiffContOnCl ℂ x (ball a r)) (init : ∀ z ∈ closedBall a r, u z 0 = x z)
    (d : ∀ z ∈ closedBall a r, Solves (c z) (dt z) (u z) 1)
    (cap : ∀ z ∈ closedBall a r, ∀ t ∈ Icc (0:ℝ) 1, ‖u z t‖ ≤ M) :
    DiffContOnCl ℂ (fun z => u z 1) (ball a r) := by
  obtain ⟨_,_,controls⟩ := compact_controls hp cap
  exact analytic_end (G:=fun z => velocity (c z) (dt z)) hx (fun _ hv => hp.velocity hv)
    init (fun z hz => runs_iff.mpr (d z hz)) controls

end Analytic
end
end AGlob.Basin.Peak.Comparison

/-! Along any complex line in the parameter box, the actual endpoints
of successive certified steps are holomorphic and enclosed. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace Analytic
variable {a : ℂ} {r : ℝ} {S : Set ℂ} {c : ℂ → Chart} {dt : ℂ → ℂ}
  {x : ℂ → CVec} {u : ℂ → ℝ → CVec} {A B D : ℂ → Set CVec}

def cost (X : ℕ → CVec) (b : Budget) (i : Fin 4) :=
  b.head i + b.radius i + ∑ j ∈ Finset.range 16, ‖X j i‖

theorem finite_cap {X : ℕ → CVec} {b : Budget} {E : Coefficients}
    {e : ℝ} {dt : ℂ} {cfg : Chart} {y : ℝ → CVec} {M t : ℝ}
    (v : Certificate cfg dt X E b e) (cm : 0 ≤ M) (small : ∀ i, cost X b i ≤ M)
    (init : ∀ i, ‖y 0 i-X 0 i‖ ≤ b.input i)
    (d : Solves cfg dt y 1) (ht : t ∈ Icc (0:ℝ) 1) : ‖y t‖ ≤ M := by
  apply (pi_norm_le_iff_of_nonneg cm).mpr
  intro i
  have bound := v.every_prefix (right_mem_Icc.mpr zero_le_one) d init t ht i
  have p : ‖path 15 X t i‖ ≤ ∑ j ∈ Finset.range 16, ‖X j i‖ :=
    lower_bound (k:=16) (a:=fun j => X j i) ht
  exact (norm_le_norm_sub_add _ _).trans ((add_le_add bound p).trans (small i))

/-- The extra assertion is a single common size bound. It follows
directly by summing the input model bounds and the accepted radii. -/
def BoundedStep (a : ℂ) (r : ℝ) (c : ℂ → Chart) (dt : ℂ → ℂ)
    (A B : ℂ → Set CVec) : Prop :=
  ∃ M ≥ 0, ∀ z ∈ closedBall a r, ∀ x ∈ A z, ∃ y : ℝ → CVec,
    y 0 = x ∧ Solves (c z) (dt z) y 1 ∧ y 1 ∈ B z ∧ ∀ t ∈ Icc (0:ℝ) 1, ‖y t‖ ≤ M

theorem from_certificates {ι : Type} [Fintype ι] {V W : ι → Vec} {out : Vec}
    {X : ℂ → ℕ → CVec} {E : ℂ → Coefficients} {b : Budget} {M e : ℝ}
    (v : ∀ z ∈ closedBall a r, Certificate (c z) (dt z) (X z) (E z) b e)
    (cm : 0 ≤ M) (small : ∀ z ∈ closedBall a r, ∀ i, cost (X z) b i ≤ M)
    (cv : ∀ j, width V j ≤ b.input j)
    (roundoff : ∀ z ∈ closedBall a r, ∀ j i, ∃ p : Fin 4 → ℝ,
      (∀ k, |(E z).endpoint i k*V j k-p k| ≤ e) ∧ W j i = ∑ k, p k)
    (charge : ∀ i, b.radius i + Fintype.card ι * (4*e) ≤ out i) :
    BoundedStep a r c dt (fun z => region (X z 0) V)
      (fun z => region (∑ l ∈ Finset.range 16, X z l) (Sum.elim W (box out))) := by
  refine ⟨M,cm,?_⟩
  intro z hz y hy
  obtain ⟨u,init,d,f⟩ := (v z hz).integrate cv (roundoff z hz) charge y hy
  change hull V (y-X z 0) at hy
  refine ⟨u,init,d,f,?_⟩
  intro t ht
  apply finite_cap (v z hz) cm (small z hz) _ d ht
  intro i
  rw [init]
  exact (hy.width_bound i).trans (cv i)

def Family (a : ℂ) (r : ℝ) (A : ℂ → Set CVec) (x : ℂ → CVec) :=
  DiffContOnCl ℂ x (ball a r) ∧ ∀ z ∈ closedBall a r, x z ∈ A z

def Link (a : ℂ) (r : ℝ) (c : ℂ → Chart) (dt : ℂ → ℂ)
    (x y : ℂ → CVec) :=
  ∀ z ∈ closedBall a r, ∃ v, v 0 = x z ∧ Solves (c z) (dt z) v 1 ∧ v 1 = y z

theorem BoundedStep.image (b : BoundedStep a r c dt A B) (reg : Regular c dt (ball a r))
    (h : Family a r A x) : ∃ y, Family a r B y ∧ Link a r c dt x y := by
  obtain ⟨M,_,data⟩ := b
  choose! u hu du bu cap using fun z hz => data z hz _ (h.2 z hz)
  exact ⟨fun z => u z 1,⟨regular_end reg h.1 hu du cap,bu⟩,
    fun z hz => ⟨u z,hu z hz,du z hz,rfl⟩⟩

/-- Keep the time increments when composing graphs, so projection onto
the real input can later refer to the same integrals. -/
inductive Flight (a : ℂ) (r : ℝ) (c : ℂ → Chart) (A : ℂ → Set CVec) :
    List (ℂ → ℂ) → (ℂ → Set CVec) → Prop where
  | start : Flight a r c A [] A
  | advance {B D : ℂ → Set CVec} {dt : ℂ → ℂ} {l : List (ℂ → ℂ)} :
      Flight a r c A l B → Regular c dt (ball a r) → BoundedStep a r c dt B D →
        Flight a r c A (dt :: l) D

inductive Chain (a : ℂ) (r : ℝ) (c : ℂ → Chart) (x : ℂ → CVec) :
    List (ℂ → ℂ) → (ℂ → CVec) → Prop where
  | start : Chain a r c x [] x
  | advance {y z : ℂ → CVec} {dt : ℂ → ℂ} {l : List (ℂ → ℂ)} :
      Chain a r c x l y → Link a r c dt y z → Chain a r c x (dt :: l) z

theorem Flight.image {l : List (ℂ → ℂ)} (f : Flight a r c A l B) (h : Family a r A x) :
    ∃ y, Family a r B y ∧ Chain a r c x l y := by
  induction f with
  | start => exact ⟨x,h,.start⟩
  | advance _ reg b ih =>
    obtain ⟨y,hy,cy⟩ := ih
    obtain ⟨z,hz,step⟩ := b.image reg hy
    exact ⟨z,hz,.advance cy step⟩

end Analytic
end
end AGlob.Basin.Peak.Comparison

/-! The holomorphic family along a real input represents precisely the
prescribed real solution at the sum of the signed time increments. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace Analytic
variable {a : ℂ} {r : ℝ} {c : ℂ → Chart} {x y : ℂ → CVec} {z : ℂ} {t : ℝ}

inductive Ends (z : ℂ) : List (ℂ → ℂ) → ℝ → Prop where
  | start : Ends z [] 0
  | next {l : List (ℂ → ℂ)} {t h : ℝ} {dt : ℂ → ℂ} :
      Ends z l t → dt z = (h:ℂ) → 0 ≤ t+h → Ends z (dt :: l) (t+h)

theorem Chain.real {l : List (ℂ → ℂ)} (ch : Chain a r c x l y) (endpt : Ends z l t)
    (hz : z ∈ closedBall a r) {v : ℝ → CVec} (d : Forward (c z) v) (init : v 0 = x z) :
    0 ≤ t ∧ v t = y z := by
  induction ch generalizing t with
  | start =>
    cases endpt
    exact ⟨le_rfl,init⟩
  | @advance u w dt l _ lk ih =>
    cases endpt with
    | @next _ s h _ prev eq pos =>
      obtain ⟨ps,es⟩ := ih prev
      obtain ⟨p,hp,dp,fin⟩ := lk z hz
      rw [eq] at dp
      have start : v (s+h*0) = p 0 := by simpa using es.trans hp.symm
      have last := (d.segment ps pos).unique dp start (right_mem_Icc.mpr zero_le_one)
      exact ⟨pos,by simpa using last.trans fin⟩

end Analytic
end
end AGlob.Basin.Peak.Comparison

/-! Time derivatives used by the event test. The same calculation works
for a real segment and a complex disc. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
namespace Chart
variable (c : Chart)
def accel (x : CVec) : CVec := applyC (c.jac x) (c.field x)
def jerk (x : CVec) (i : Fin 4) :=
  2*c.scale*c.bil (c.field x) (c.field x) i + applyC (c.jac x) (c.accel x) i

variable {𝕜 : Type} [NontriviallyNormedField 𝕜] [NormedAlgebra 𝕜 ℂ]
  {S : Set 𝕜} {x : 𝕜 → CVec} {u : CVec} {t : 𝕜}

theorem form_deriv (d : ∀ i, HasDerivWithinAt (fun s => x s i) (u i) S t) :
    HasDerivWithinAt (fun s => c.form (x s)) (c.form u) S t :=
  (((d 0).fun_add ((d 1).const_mul c.k)).fun_add (d 2)).fun_add ((d 3).const_mul c.m)

theorem field_deriv (d : ∀ i, HasDerivWithinAt (fun s => x s i) (u i) S t) (i : Fin 4) :
    HasDerivWithinAt (fun s => c.field (x s) i) (applyC (c.jac (x t)) u i) S t := by
  fin_cases i
  · have g := ((d 0).const_mul c.gain).fun_sub
      ((((d 0).const_mul c.scale).const_add c.p).fun_mul (c.form_deriv d))
    apply g.congr_deriv
    simp [applyC,jac,linear,linJac,Fin.sum_univ_succ,form]
    ring
  · have g := (((((((d 3).const_mul c.scale).const_add c.v).fun_mul
      (d 0)).fun_add ((d 3).const_mul c.p)).const_mul c.g).fun_sub
      ((((d 2).const_mul c.scale).const_add (c.d+c.q)).fun_mul (d 1))).fun_sub ((d 2).const_mul c.q)
    apply g.congr_deriv
    simp [applyC,jac,linear,linJac,Fin.sum_univ_succ]
    ring
  · apply (((d 1).fun_sub (d 2)).const_mul c.e).congr_deriv
    simp [applyC,jac,linear,linJac,Fin.sum_univ_succ]
    ring
  · apply ((((d 1).fun_sub (d 3)).add_const c.h).const_mul c.f).congr_deriv
    simp [applyC,jac,linear,linJac,Fin.sum_univ_succ]
    ring

theorem linJac_deriv (d : ∀ i, HasDerivWithinAt (fun s => x s i) (u i) S t) (i j : Fin 4) :
    HasDerivWithinAt (fun s => c.linJac (x s) i j) (c.linJac u i j) S t := by
  have k := c.form_deriv d
  fin_cases i <;> fin_cases j <;> simp [linJac]
  · exact k.neg.fun_sub (d 0)
  · exact ((d 0).const_mul c.k).neg
  · exact (d 0).neg
  · exact ((d 0).const_mul c.m).neg
  · exact (d 3).const_mul c.g
  · exact (d 2).neg
  · exact (d 1).neg
  · exact (d 0).const_mul c.g
  all_goals exact hasDerivWithinAt_const _ _ _

theorem linJac_self (v : CVec) (i : Fin 4) : applyC (c.linJac v) v i = 2*c.bil v v i := by
  fin_cases i <;> simp [linJac,bil,applyC,Fin.sum_univ_succ,form] <;> ring

theorem accel_deriv (d : ∀ i, HasDerivWithinAt (fun s => x s i) (c.field (x t) i) S t)
    (i : Fin 4) : HasDerivWithinAt (fun s => c.accel (x s) i) (c.jerk (x t) i) S t := by
  have j (k) : HasDerivWithinAt (fun s => c.jac (x s) i k)
      (c.scale*c.linJac (c.field (x t)) i k) S t :=
    ((c.linJac_deriv d i k).const_mul c.scale).const_add (c.linear i k)
  have f (k) : HasDerivWithinAt (fun s => c.field (x s) k) (c.accel (x t) k) S t :=
    c.field_deriv d k
  apply (HasDerivWithinAt.fun_sum (u:=Finset.univ)
    (A:=fun k s => c.jac (x s) i k * c.field (x s) k)
    (A':=fun k => c.scale*c.linJac (c.field (x t)) i k*c.field (x t) k +
      c.jac (x t) i k * c.accel (x t) k) (fun k _ => (j k).fun_mul (f k))).congr_deriv
  rw [Finset.sum_add_distrib,jerk,mul_comm 2 c.scale,mul_assoc,←linJac_self]
  simp only [applyC,Finset.mul_sum,mul_assoc]

theorem velocity_deriv {dt : ℂ} (d : ∀ i, HasDerivWithinAt (fun s => x s i)
    (dt*c.field (x t) i) S t) (i : Fin 4) :
    HasDerivWithinAt (fun s => c.field (x s) i) (dt*c.accel (x t) i) S t := by
  apply (c.field_deriv (u:=fun j => dt*c.field (x t) j) d i).congr_deriv
  simp only [applyC,accel,Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => mul_left_comm _ _ _

end Chart
end
end AGlob.Basin.Peak.Comparison

/-! The strict velocity test in event.hpp provides a full complex
time disc, bounded solution, and a bound for the second time derivative
of the scalar event function. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric

theorem interval_change {T B : ℝ} {u v : ℝ → ℂ} (ht : T ∈ Icc (0:ℝ) 1)
    (d : ∀ t ∈ Icc 0 T, HasDerivWithinAt u (v t) (Icc 0 T) t)
    (h : ∀ t ∈ Icc 0 T, ‖v t‖ ≤ B) :
    ∀ t ∈ Icc 0 T, ‖u t - u 0‖ ≤ B := by
  intro t t0
  have bound := (convex_Icc 0 T).norm_image_sub_le_of_norm_hasDerivWithin_le d h
    (left_mem_Icc.mpr ht.1) t0
  rw [sub_zero,Real.norm_of_nonneg t0.1] at bound
  exact bound.trans (mul_le_of_le_one_right ((norm_nonneg _).trans (h t t0)) (t0.2.trans ht.2))

structure TimeTube (c : Chart) (x : CVec) (r M : ℝ) (w k : Vec) : Prop where
  pos : 0 < r
  cost : ∀ i, 0 ≤ k i
  strict : ∀ i, ‖c.field x i‖ + r*k i < w i
  accel : ∀ y, (∀ j, ‖y j-x j‖ ≤ r*w j) → (∀ j, ‖c.field y j‖ ≤ w j) →
    ∀ i, ‖c.accel y i‖ ≤ k i
  jerk : ∀ y, (∀ j, ‖y j-x j‖ ≤ r*w j) → (∀ j, ‖c.field y j-c.field x j‖ ≤ r*k j) →
    ‖c.jerk y 1‖ ≤ M

namespace TimeTube
variable {c : Chart} {x : CVec} {r M T : ℝ} {w k : Vec} {dt : ℂ} {y : ℝ → CVec}
  (h : TimeTube c x r M w k)
include h

theorem start (i : Fin 4) : ‖c.field x i‖ < w i :=
  lt_of_le_of_lt (le_add_of_nonneg_right (mul_nonneg h.pos.le (h.cost i))) (h.strict i)

theorem conditional (ht : T ∈ Icc (0:ℝ) 1) (step : ‖dt‖ ≤ r)
    (init : y 0 = x) (d : Solves c dt y T)
    (box : ∀ t ∈ Icc 0 T, ∀ j, ‖c.field (y t) j‖ ≤ w j) :
    (∀ t ∈ Icc 0 T, ∀ j, ‖y t j-x j‖ ≤ r*w j) ∧
    ∀ t ∈ Icc 0 T, ∀ j, ‖c.field (y t) j-c.field x j‖ ≤ r*k j := by
  have state : ∀ t ∈ Icc 0 T, ∀ j, ‖y t j-x j‖ ≤ r*w j := by
    intro t a j
    rw [←init]
    exact interval_change (u:=fun s => y s j) (v:=fun s => dt*c.field (y s) j)
      ht (fun s hs => d s hs j) (fun s hs => (norm_mul _ _).trans_le
        (mul_le_mul step (box s hs j) (norm_nonneg _) h.pos.le)) t a
  refine ⟨state,?_⟩
  intro t a j
  rw [←init]
  exact interval_change (u:=fun s => c.field (y s) j) (v:=fun s => dt*c.accel (y s) j)
    ht (fun s hs => c.velocity_deriv (d s hs) j) (fun s hs => (norm_mul _ _).trans_le
      (mul_le_mul step (h.accel _ (state s hs) (box s hs) j) (norm_nonneg _) h.pos.le)) t a

theorem enclose (ht : T ∈ Icc (0:ℝ) 1) (step : ‖dt‖ ≤ r)
    (init : y 0 = x) (d : Solves c dt y T) :
    (∀ t ∈ Icc 0 T, ∀ j, ‖y t j-x j‖ ≤ r*w j) ∧
    ∀ t ∈ Icc 0 T, ∀ j, ‖c.field (y t) j-c.field x j‖ ≤ r*k j := by
  apply h.conditional ht step init d
  intro t a i
  by_contra! over
  have cont : ∀ j, ContinuousOn (fun s => ‖c.field (y s) j‖) (Icc 0 T) := fun j s hs =>
    (c.velocity_deriv (d s hs) j).continuousWithinAt.norm
  have first : ∀ j, ‖c.field (y 0) j‖ < w j := fun j => by rw [init]; exact h.start j
  obtain ⟨u,hu,⟨j,bad⟩,box⟩ := first_contact (w:=fun r i => ‖c.field (y r) i‖) cont first
    ⟨t,a,i,over.le⟩
  have inc : Icc (0:ℝ) u ⊆ Icc (0:ℝ) T := Icc_subset_Icc_right hu.2
  have restr : Solves c dt y u := fun s hs l => (d s (inc hs) l).mono inc
  have diff := (h.conditional ⟨hu.1,hu.2.trans ht.2⟩ step init restr box).2 u
    (right_mem_Icc.mpr hu.1) j
  have lim := (norm_le_norm_sub_add _ _).trans (add_le_add diff le_rfl)
  exact (h.strict j).not_ge (bad.trans (lim.trans_eq (add_comm _ _)))

theorem speed_bound (ht : T ∈ Icc (0:ℝ) 1) (step : ‖dt‖ ≤ r)
    (init : y 0 = x) (d : Solves c dt y T) (t : ℝ) (a : t ∈ Icc 0 T) :
    ‖y t‖ ≤ ‖x‖ + r*‖w‖ := by
  apply (pi_norm_le_iff_of_nonneg (add_nonneg (norm_nonneg _) (mul_nonneg h.pos.le (norm_nonneg _)))).mpr
  intro j
  have e := (h.enclose ht step init d).1 t a j
  rw [add_comm]
  exact (norm_le_norm_sub_add _ _).trans (add_le_add
    (e.trans (mul_le_mul_of_nonneg_left (vec_le w j) h.pos.le)) (norm_le_pi_norm x j))

theorem exists_path (step : ‖dt‖ ≤ r) : ∃ y : ℝ → CVec, y 0 = x ∧ Solves c dt y 1 := by
  have p := mul_nonneg h.pos.le (norm_nonneg w)
  have st : ‖x‖ < ‖x‖ + r*‖w‖ + 1 := by linarith
  obtain ⟨z,init,d⟩ := run_exists (velocity_smooth c dt) st (fun t ht y init d =>
    (h.speed_bound ht step init (runs_iff.mp d) t (right_mem_Icc.mpr ht.1)).trans_lt
      (lt_add_of_pos_right _ zero_lt_one))
  exact ⟨z,init,runs_iff.mp d⟩

end TimeTube
end
end AGlob.Basin.Peak.Comparison

/-! Construction of the time-disc map by radial integration.
Real radial differentiation identifies its complex derivative. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace TimeTube
variable {c : Chart} {x : CVec} {r M : ℝ} {w k : Vec} {dt : ℂ}

open Classical in
def branch (c : Chart) (x : CVec) (z : ℂ) : ℝ → CVec :=
  if h : ∃ y : ℝ → CVec, y 0 = x ∧ Solves c z y 1 then h.choose else fun _ => x

def endAt (c : Chart) (x : CVec) (z : ℂ) := branch c x z 1

variable (h : TimeTube c x r M w k)
include h

theorem branch_spec (step : ‖dt‖ ≤ r) :
    branch c x dt 0 = x ∧ Solves c dt (branch c x dt) 1 := by
  rw [branch,dif_pos (h.exists_path step)]
  exact (h.exists_path step).choose_spec

theorem endpoint (step : ‖dt‖ ≤ r) :
    (∀ i, ‖endAt c x dt i - x i‖ ≤ r*w i) ∧
    (∀ i, ‖c.field (endAt c x dt) i - c.field x i‖ ≤ r*k i) ∧ ‖c.jerk (endAt c x dt) 1‖ ≤ M := by
  obtain ⟨init,d⟩ := h.branch_spec step
  have one : (1:ℝ) ∈ Icc (0:ℝ) 1 := right_mem_Icc.mpr zero_le_one
  obtain ⟨a,b⟩ := h.enclose one step init d
  exact ⟨a 1 one,b 1 one,h.jerk _ (a 1 one) (b 1 one)⟩

theorem ray (step : ‖dt‖ ≤ r) (s : ℝ) (hs : s ∈ Icc (0:ℝ) 1) :
    endAt c x (↑s * dt) = branch c x dt s := by
  have short : ‖(s:ℂ)*dt‖ ≤ r := by
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg hs.1]
    exact (mul_le_of_le_one_left (norm_nonneg _) hs.2).trans step
  obtain ⟨i0,d0⟩ := h.branch_spec short
  obtain ⟨i1,d1⟩ := h.branch_spec step
  have incl : MapsTo (fun t => s*t) (Icc (0:ℝ) 1) (Icc 0 1) := fun t ht =>
    ⟨mul_nonneg hs.1 ht.1,(mul_le_of_le_one_left ht.1 hs.2).trans ht.2⟩
  have de : Solves c (↑s * dt) (fun t => branch c x dt (s*t)) 1 := by
    intro t ht j
    have dh : HasDerivAt (fun v => s*v) s t := by simpa using (hasDerivAt_id' t).const_mul s
    apply ((d1 _ (incl ht) j).scomp t dh.hasDerivWithinAt incl).congr_deriv
    rw [Complex.real_smul,mul_assoc]
  have e := d0.unique de (by simpa using i0.trans i1.symm) (right_mem_Icc.mpr zero_le_one)
  simpa only [endAt,mul_one] using e

theorem initial : endAt c x 0 = x := by
  have small : ‖(0:ℂ)‖ ≤ r := by simpa using h.pos.le
  simpa using (h.ray small 0 (left_mem_Icc.mpr zero_le_one)).trans (h.branch_spec small).1

theorem regular : DiffContOnCl ℂ (endAt c x) (ball 0 r) := by
  have reg : Analytic.Regular (fun _ => c) id (ball 0 r) := by
    apply Differentiable.diffContOnCl
    apply differentiable_pi.mpr
    intro i
    fin_cases i <;> simp [Analytic.pack]
  have data (z : ℂ) (hz : z ∈ closedBall (0:ℂ) r) := h.branch_spec (mem_closedBall_zero_iff.mp hz)
  exact Analytic.regular_end (x:=fun _ => x) (u:=branch c x) (M:=‖x‖+r*‖w‖)
    reg diffContOnCl_const (fun z hz => (data z hz).1) (fun z hz => (data z hz).2)
    (fun z hz => h.speed_bound (right_mem_Icc.mpr zero_le_one)
      (mem_closedBall_zero_iff.mp hz) (data z hz).1 (data z hz).2)

theorem real_end {t d : ℝ} {y : ℝ → CVec} (step : ‖(d:ℂ)‖ ≤ r) (f : Forward c y)
    (start : 0 ≤ t) (stop : 0 ≤ t+d) (init : y t = x) : endAt c x d = y (t+d) := by
  obtain ⟨a,b⟩ := h.branch_spec step
  have e := b.unique (f.segment start stop) (by simpa using a.trans init.symm)
    (right_mem_Icc.mpr zero_le_one)
  simpa only [endAt,mul_one] using e

end TimeTube
end
end AGlob.Basin.Peak.Comparison

/-! In the interior, the holomorphic endpoint has time derivative equal
to the field. At the center use a nonzero reference radius and s = 0. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric
namespace TimeTube
variable {c : Chart} {x : CVec} {r M : ℝ} {w k : Vec} {dt : ℂ}
  (h : TimeTube c x r M w k)
include h

theorem along {z : ℂ} (nz : z ≠ 0) (step : ‖z‖ ≤ r) {s : ℝ} (hs : s ∈ Icc (0:ℝ) 1)
    (inside : ‖(s:ℂ)*z‖ < r) (i : Fin 4) :
    HasDerivAt (fun d => endAt c x d i) (c.field (endAt c x (↑s*z)) i) (↑s*z) := by
  let f := fun v => endAt c x v i
  have der : DifferentiableAt ℂ f (↑s*z) := differentiableAt_pi.mp
    (h.regular.differentiableAt isOpen_ball (mem_ball_zero_iff.mpr inside)) i
  have inner : HasDerivAt (fun t : ℝ => (t:ℂ)*z) z s := by
    simpa using (((hasDerivAt_id' s).ofReal_comp).mul_const z)
  have bychain := der.hasDerivAt.scomp s inner
  have second : HasDerivWithinAt (fun t => branch c x z t i)
      (z * deriv f (↑s*z)) (Icc 0 1) s := by
    refine bychain.hasDerivWithinAt.congr ?_ ?_
    · intro t ht
      exact congrFun (h.ray step t ht).symm i
    · exact congrFun (h.ray step s hs).symm i
  have eq := UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc zero_lt_one s hs) second
    ((h.branch_spec step).2 s hs i)
  apply der.hasDerivAt.congr_deriv
  rw [h.ray step s hs]
  exact mul_left_cancel₀ nz eq

theorem ode (step : ‖dt‖ < r) (i : Fin 4) :
    HasDerivAt (fun d => endAt c x d i) (c.field (endAt c x dt) i) dt := by
  by_cases z : dt = 0
  · subst dt
    have mag : ‖(r:ℂ)‖ ≤ r := by rw [Complex.norm_real,Real.norm_of_nonneg h.pos.le]
    simpa using h.along (Complex.ofReal_ne_zero.mpr h.pos.ne') mag (s:=0)
      (left_mem_Icc.mpr zero_le_one) (by simpa using h.pos) i
  · simpa using h.along z step.le (s:=1) (right_mem_Icc.mpr zero_le_one) (by simpa) i

theorem event_deriv (step : ‖dt‖ < r) (i : Fin 4) :
    HasDerivAt (fun d => c.field (endAt c x d) i) (c.accel (endAt c x dt) i) dt := by
  exact hasDerivWithinAt_univ.mp (c.field_deriv (x:=endAt c x) (u:=c.field (endAt c x dt))
    (fun j => (h.ode step j).hasDerivWithinAt) i)

theorem slope_deriv (step : ‖dt‖ < r) (i : Fin 4) :
    HasDerivAt (fun d => c.accel (endAt c x d) i) (c.jerk (endAt c x dt) i) dt := by
  exact hasDerivWithinAt_univ.mp (c.accel_deriv (x:=endAt c x)
    (fun j => (h.ode step j).hasDerivWithinAt) i)

theorem variation {ρ : ℝ} (step : ‖dt‖ ≤ ρ) (hr : ρ < r) (pm : 0 ≤ M) :
    ‖c.accel (endAt c x dt) 1 - c.accel x 1‖ ≤ ρ*M := by
  have pos := (norm_nonneg _).trans step
  have incl (z : ℂ) (hz : z ∈ closedBall (0:ℂ) ρ) : ‖z‖ < r :=
    (mem_closedBall_zero_iff.mp hz).trans_lt hr
  have q := (convex_closedBall (0:ℂ) ρ).norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun z hz => (h.slope_deriv (incl z hz) 1).hasDerivWithinAt)
    (fun z hz => (h.endpoint (incl z hz).le).2.2)
    (mem_closedBall_self pos) (mem_closedBall_zero_iff.mpr step)
  rw [h.initial,sub_zero] at q
  exact q.trans ((mul_le_mul_of_nonneg_left step pm).trans_eq (mul_comm M ρ))

end TimeTube
end
end AGlob.Basin.Peak.Comparison

/-! Regularity on parameter-dependent graphs of the time correction,
and conjugation symmetry for real inputs. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 360000
set_option maxRecDepth 8192
open Metric
def conjugate (x : CVec) : CVec := fun i => starRingEnd ℂ (x i)
def RealField (c : Chart) := ∀ y, c.field (conjugate y) = conjugate (c.field y)

namespace TimeTube
variable {c : Chart} {x : CVec} {r M : ℝ} {w k : Vec} {dt : ℂ}

theorem symmetric (h : TimeTube c x r M w k) (re : RealField c) (init : conjugate x = x)
    (step : ‖dt‖ ≤ r) :
    endAt c x (starRingEnd ℂ dt) = conjugate (endAt c x dt) := by
  obtain ⟨eq,d⟩ := h.branch_spec step
  obtain ⟨ce,cd⟩ := h.branch_spec (dt:=starRingEnd ℂ dt) (by rwa [Complex.norm_conj])
  have sol : Solves c (starRingEnd ℂ dt) (fun s => conjugate (branch c x dt s)) 1 := by
    intro t ht i
    apply (d t ht i).star.congr_deriv
    simp only [Complex.star_def,map_mul]
    rw [re _]
    rfl
  have first : branch c x (starRingEnd ℂ dt) 0 = conjugate (branch c x dt 0) := by
    rw [ce,eq,init]
  exact cd.unique sol first (right_mem_Icc.mpr zero_le_one)

end TimeTube

namespace Analytic
variable {a : ℂ} {r ρ M : ℝ} {w k : Vec} {c : ℂ → Chart} {x : ℂ → CVec} {dt : ℂ → ℂ}
  {S : Set ℂ}

def RegularChart (c : ℂ → Chart) (S : Set ℂ) := Regular c (fun _ => 1) S

theorem RegularChart.change (reg : RegularChart c S) (d : DiffContOnCl ℂ dt S) :
    Regular c dt S := by
  have p : DiffContOnCl ℂ (fun z => pack (c z) 1) S := reg
  have comp : ∀ i, DiffContOnCl ℂ (fun z => pack (c z) (dt z) i) S := by
    intro i
    by_cases e : i = 12
    · subst i
      exact d
    · have eq : (fun z => pack (c z) (dt z) i) = (fun z => pack (c z) 1 i) := by
        funext z
        fin_cases i <;> simp [pack] at e ⊢
      rw [eq]
      exact ⟨differentiableOn_pi.mp p.1 i,continuousOn_pi.mp p.2 i⟩
  exact ⟨differentiableOn_pi.mpr fun i => (comp i).1,continuousOn_pi.mpr fun i => (comp i).2⟩

theorem RegularChart.first (reg : RegularChart c S) (d : DiffContOnCl ℂ x S) :
    DiffContOnCl ℂ (fun z => (c z).field (x z) 1) S := by
  have e := (reg.change (dt:=fun _ => 1) diffContOnCl_const).velocity d
  have p := And.intro (differentiableOn_pi.mp e.1 1) (continuousOn_pi.mp e.2 1)
  exact ⟨by simpa only [velocity,one_mul] using p.1,by simpa only [velocity,one_mul] using p.2⟩

def jointSlope (v : Params × CVec) := (unpack v.1).accel v.2 1

theorem jointSlope_analytic : Differentiable ℂ jointSlope := by
  unfold jointSlope
  simp [Chart.accel,applyC,Fin.sum_univ_succ,Chart.jac,Chart.linear,
    Chart.linJac,Chart.field,Chart.form,unpack]
  fun_prop

theorem RegularChart.second (reg : RegularChart c S) (d : DiffContOnCl ℂ x S) :
    DiffContOnCl ℂ (fun z => (c z).accel (x z) 1) S := by
  have pair : DiffContOnCl ℂ (fun z => (pack (c z) 1,x z)) S :=
    ⟨reg.1.prodMk d.1,reg.2.prodMk d.2⟩
  have unpack_pack (b : Chart) : unpack (pack b 1) = b := by simp [unpack,pack]
  simpa only [Function.comp_def,jointSlope,unpack_pack] using jointSlope_analytic.comp_diffContOnCl pair

open TimeTube in
theorem correction (reg : RegularChart c (ball a r)) (hx : DiffContOnCl ℂ x (ball a r))
    (h : ∀ z ∈ closedBall a r, TimeTube (c z) (x z) ρ M w k)
    (der : DiffContOnCl ℂ dt (ball a r)) (small : ∀ z ∈ closedBall a r, ‖dt z‖ ≤ ρ) :
    DiffContOnCl ℂ (fun z => endAt (c z) (x z) (dt z)) (ball a r) := by
  have pair (z : ℂ) (hz : z ∈ closedBall a r) := (h z hz).branch_spec (small z hz)
  obtain ⟨B,hB⟩ := (isCompact_closedBall _ _).exists_bound_of_continuousOn hx.continuousOn_ball
  apply regular_end (u:=fun z => branch (c z) (x z) (dt z)) (M:=B+ρ*‖w‖)
    (reg.change der) hx (fun z hz => (pair z hz).1) (fun z hz => (pair z hz).2)
  intro z hz t ht
  exact ((h z hz).speed_bound (right_mem_Icc.mpr zero_le_one) (small z hz)
    (pair z hz).1 (pair z hz).2 t ht).trans (add_le_add (hB z hz) le_rfl)

end Analytic
end
end AGlob.Basin.Peak.Comparison

#print axioms AGlob.Basin.Peak.Comparison.Analytic.single
#print axioms AGlob.Basin.Peak.Comparison.Analytic.analytic_end
#print axioms AGlob.Basin.Peak.Comparison.Analytic.regular_end
#print axioms AGlob.Basin.Peak.Comparison.Analytic.from_certificates
#print axioms AGlob.Basin.Peak.Comparison.Analytic.Flight.image
#print axioms AGlob.Basin.Peak.Comparison.Analytic.Chain.real
#print axioms AGlob.Basin.Peak.Comparison.Chart.velocity_deriv
#print axioms AGlob.Basin.Peak.Comparison.Chart.accel_deriv
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.enclose
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.exists_path
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.regular
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.real_end
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.event_deriv
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.slope_deriv
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.variation
#print axioms AGlob.Basin.Peak.Comparison.TimeTube.symmetric
#print axioms AGlob.Basin.Peak.Comparison.Analytic.correction
```

### File `AASEventTests`

```lean
/-
AAS, lower interval. A proof from the local arithmetic and chart tests.
By @0thomas with Codex (GPT-6). This builds on the section and integer
calculation in desk #17917 and the approach of @rdrd111 in biology PR #590.

The hypothesis AGlob.Basin.Peak.Comparison.VerifiedBoxes has no differential
equation solutions as input. It still requires the cover, polynomial and
chart bounds and the numerical inequalities. The external computation that
checks them is separate. This implication is a theorem in Lean.
-/
import AASPeakTests
import AASAnalytic

set_option format.width 180

/-! Close the gap between the time tube and NewtonTest. All derivative
bounds are used on an interior subdisc, chosen by the strict margin. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic
variable {r m M a : ℝ}

theorem smaller_radius (hr : 0 < r) (room : a < r*(m-r*M)) :
    ∃ ρ : ℝ, 0 < ρ ∧ ρ < r ∧ a < ρ*(m-ρ*M) := by
  have g : Continuous (fun t : ℝ => t*(m-t*M)) := by fun_prop
  have nb : ∀ᶠ t : ℝ in 𝓝 r, a < t*(m-t*M) :=
    (g.continuousAt (x:=r)).eventually (lt_mem_nhds room)
  obtain ⟨ρ,lt,hp,e⟩ := ((frequently_lt_nhds r).and_eventually ((lt_mem_nhds hr).and nb)).exists
  exact ⟨ρ,hp,lt,e⟩

def event (c : ℂ → Chart) (x : ℂ → CVec) (z u : ℂ) :=
  (c z).field (endAt (c z) (x z) u) 1
def eventSlope (c : ℂ → Chart) (x : ℂ → CVec) (z u : ℂ) :=
  (c z).accel (endAt (c z) (x z) u) 1
def eventNext (c : ℂ → Chart) (x : ℂ → CVec) (z u : ℂ) :=
  (c z).jerk (endAt (c z) (x z) u) 1

structure Locate (o : ℂ) (R r m M a : ℝ) (c : ℂ → Chart) (x : ℂ → CVec) (w k : Vec) : Prop where
  pos : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  chart : RegularChart c (ball o R)
  input : DiffContOnCl ℂ x (ball o R)
  tube : ∀ z ∈ closedBall o R, TimeTube (c z) (x z) r M w k
  value : ∀ z ∈ closedBall o R, ‖(c z).field (x z) 1‖ ≤ a
  center : ∀ z ∈ closedBall o R, ((c z).accel (x z) 1).re ≤ -m
  real : ∀ u : ℝ, (u:ℂ) ∈ closedBall o R → RealField (c u) ∧ conjugate (x u) = x u

namespace Locate
variable {o : ℂ} {R ρ : ℝ} {w k : Vec} {c : ℂ → Chart} {x : ℂ → CVec}
  (h : Locate o R r m M a c x w k)
include h

theorem symmetry (le : ρ ≤ r) : SymmetricEquation o R ρ (event c x) := by
  intro u hu d hd
  obtain ⟨re,init⟩ := h.real u hu
  unfold event
  rw [(h.tube _ hu).symmetric re init (hd.trans le),re]
  rfl

theorem newton (hr : 0 < ρ) (lt : ρ < r) (room : a < ρ*(m-ρ*M)) :
    NewtonTest o R ρ m M a (event c x) (eventSlope c x) (eventNext c x) where
  radius := hr
  slope := h.slope
  second := h.second
  initial := h.initial
  strict := (mul_le_mul_of_nonneg_right lt.le h.second).trans_lt h.strict
  room := room
  regular := by
    intro v hv
    exact h.chart.first (correction h.chart h.input h.tube hv.regular
      (fun z hz => (hv.bound z hz).trans lt.le))
  central := by
    have d : DiffContOnCl ℂ (fun z => endAt (c z) (x z) 0) (ball o R) :=
      correction h.chart h.input h.tube diffContOnCl_const
        (fun _ _ => by simpa using h.pos.le)
    exact h.chart.second d
  center := by
    intro z hz
    rw [eventSlope,(h.tube z hz).initial]
    exact h.center z hz
  residual := by
    intro z hz
    rw [event,(h.tube z hz).initial]
    exact h.value z hz
  first_deriv := fun z hz _ hd => (h.tube z hz).event_deriv ((mem_closedBall_zero_iff.mp hd).trans_lt lt) 1
  next_deriv := fun z hz _ hd => (h.tube z hz).slope_deriv ((mem_closedBall_zero_iff.mp hd).trans_lt lt) 1
  bound := fun z hz _ hd => ((h.tube z hz).endpoint ((mem_closedBall_zero_iff.mp hd).trans lt.le)).2.2

theorem find :
    ∃ T : ℂ → ℂ, Graph o R r T ∧
      (∀ z ∈ closedBall o R, ‖T z‖ < r ∧ event c x z (T z) = 0 ∧ (eventSlope c x z (T z)).re < 0) ∧
      ∀ u : ℝ, (u:ℂ) ∈ closedBall o R → (T u).im = 0 := by
  obtain ⟨_,pos,lt,room⟩ := smaller_radius h.pos h.room
  obtain ⟨T,ht,d,re⟩ := (h.newton pos lt room).real_root (h.symmetry lt.le)
  exact ⟨T,⟨ht.regular,fun z hz => (ht.bound z hz).trans lt.le⟩,
    fun z hz => ⟨(d z hz).1.trans lt,(d z hz).2⟩,re⟩

end Locate
end
end AGlob.Basin.Peak.Comparison

/-! Specialization of the complex field to the real parameters and the
two real coordinate systems used by the global argument. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Bio.oncolytic_virotherapy_abernathy_conjecture

def unscaledChart (b : ℝ) : Chart :=
  ⟨dd,ee,ff,gg,kk,mm,0,0,0,shiftQ b,1,1⟩
def scaledChart (b a : ℝ) : Chart :=
  ⟨dd,ee,ff,gg,kk,mm,pw b,qw b,qw b/b,0,0,a⟩
def liftPt (u : Pt) : CVec := fun i => (u i:ℂ)
def unshift (b a : ℝ) (u : Pt) : Pt :=
  fun i => (u i - shift b a 0 i)/a

theorem unshift_inv {a : ℝ} (p : a ≠ 0) (b : ℝ) (u : Pt) :
    shift b a (unshift b a u) = u := by
  funext i
  fin_cases i <;> simp [unshift,shift,mul_div_cancel₀ _ p]

theorem real_field (b : ℝ) (u : Pt) :
    (unscaledChart b).field (liftPt u) = liftPt (Entry.rhs b u) := by
  funext i
  fin_cases i <;> simp [unscaledChart,Chart.field,Chart.form,Entry.rhs,kon,liftPt] <;> ring

theorem scaled_field (b a : ℝ) (u : Pt) :
    (scaledChart b a).field (liftPt u) = liftPt (scaled b a u) := by
  funext i
  fin_cases i <;> simp [scaledChart,Chart.field,Chart.form,scaled,kon,liftPt] <;> ring

theorem scaled_gain {b : ℝ} (bp : 0 < b) (a : ℝ) :
    let c := scaledChart b a
    c.gain = 1 - (c.p + c.k*c.q + c.q + c.m*c.v) := by
  have e := pqi_sum bp
  have s : 0 = 1 - (pw b + kk*qw b + qw b + mm*(qw b/b)) := by linarith
  simpa [scaledChart] using congrArg Complex.ofReal s

theorem real_path {b : ℝ} {y : ℝ → Pt} (h : Entry.Ahead b y) :
    Forward (unscaledChart b) (fun s => liftPt (y s)) := by
  intro t ht i
  simp only [real_field]
  exact (hasDerivWithinAt_pi.mp (h t ht) i).ofReal_comp

theorem scaled_path {b a : ℝ} {y : ℝ → Pt} (bp : 0 < b) (ap : a ≠ 0) (h : Entry.Ahead b y) :
    Forward (scaledChart b a) (fun s => liftPt (unshift b a (y s))) := by
  intro t ht i
  have hs : Entry.rhs b (y t) = a • scaled b a (unshift b a (y t)) := by
    simpa only [unshift_inv ap] using unscale bp a (unshift b a (y t))
  have d := (((hasDerivWithinAt_pi.mp (h t ht) i).sub_const (shift b a 0 i)).div_const a)
  rw [hs,Pi.smul_apply,smul_eq_mul,mul_div_cancel_left₀ _ ap] at d
  simp only [scaled_field]
  exact d.ofReal_comp

theorem marks_unscaled (b : ℝ) (z : State) :
    let c := unscaledChart b
    let x := liftPt (Entry.encode z)
    c.field x 1 = (mark b z:ℂ) ∧ c.accel x 1 = (bend b z:ℂ) := by
  dsimp only
  constructor
  · rw [real_field]; rfl
  · rw [Chart.accel,real_field]
    simp [Chart.jac,Chart.linear,Chart.linJac,unscaledChart,liftPt,applyC,Fin.sum_univ_succ,bend]
    ring

theorem marks_scaled {b a : ℝ} (bp : 0 < b) (ap : a ≠ 0) (z : State) :
    let c := scaledChart b a
    let x := liftPt (unshift b a (Entry.encode z))
    (a:ℂ)*c.field x 1 = (mark b z:ℂ) ∧ (a:ℂ)*c.accel x 1 = (bend b z:ℂ) := by
  let u := unshift b a (Entry.encode z)
  have e : Entry.encode z = shift b a u := (unshift_inv ap b _).symm
  have d : Entry.rhs b (Entry.encode z) = a • scaled b a u := e ▸ unscale bp a u
  change (a:ℂ)*(scaledChart b a).field (liftPt u) 1 = ↑(Entry.rhs b (Entry.encode z) 1) ∧
    (a:ℂ)*(scaledChart b a).accel (liftPt u) 1 = ↑(bend b z)
  constructor
  · rw [scaled_field,d,Pi.smul_apply,smul_eq_mul,Complex.ofReal_mul]; rfl
  · rw [Chart.accel,scaled_field]
    unfold bend
    simp only [d]
    simp only [e]
    simp [Chart.jac,Chart.linear,Chart.linJac,scaledChart,liftPt,applyC,Fin.sum_univ_succ,shift]
    ring

end
end AGlob.Basin.Peak.Comparison

/-! Map the time-disc checks to strict real event brackets and the
neighborhood of uniqueness in the original coordinates. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

theorem TimeTube.closed_variation {c : Chart} {x : CVec} {r M : ℝ} {w k : Vec}
    (h : TimeTube c x r M w k) (pm : 0 ≤ M) {dt : ℂ} (step : ‖dt‖ ≤ r) :
    ‖c.accel (endAt c x dt) 1 - c.accel x 1‖ ≤ r*M := by
  let g (z : ℂ) := ‖c.accel (endAt c x z) 1 - c.accel x 1‖
  have const : RegularChart (fun _ => c) (ball (0:ℂ) r) := diffContOnCl_const
  have cont : ContinuousOn g (closedBall 0 r) :=
    ((const.second h.regular).continuousOn_ball.sub continuousOn_const).norm
  have sub : ball (0:ℂ) r ⊆ closedBall 0 r ∩ g ⁻¹' Ici 0 ∩ g ⁻¹' Iic (r*M) := by
    intro z hz
    have lt := mem_ball_zero_iff.mp hz
    exact ⟨⟨ball_subset_closedBall hz,norm_nonneg _⟩,
      (h.variation le_rfl lt pm).trans (mul_le_mul_of_nonneg_right lt.le pm)⟩
  have cap := closure_minimal (t:=closedBall 0 r ∩ g ⁻¹' Iic (r*M))
    (fun z hz => ⟨(sub hz).1.1,(sub hz).2⟩)
    (cont.preimage_isClosed_of_isClosed isClosed_closedBall isClosed_Iic)
  rw [closure_ball _ h.pos.ne'] at cap
  exact (cap (mem_closedBall_zero_iff.mpr step)).2

structure Actual (b : ℝ) (z : State) (c : Chart) (l : ℝ) (y : ℝ → CVec) : Prop where
  pos : 0 < l
  flow : Forward c y
  first : ∀ t, (l:ℂ)*c.field (y t) 1 = (trace b z t:ℂ)
  second : ∀ t, (l:ℂ)*c.accel (y t) 1 = (bend b (trajectory b z t):ℂ)

namespace Actual
variable {b l p r m M : ℝ} {z : State} {c : Chart} {w k : Vec} {y : ℝ → CVec}

theorem ordinary (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    Actual b z (unscaledChart b) 1 (fun t => liftPt (Entry.encode (trajectory b z t))) where
  pos := zero_lt_one
  flow := real_path (Entry.encode_forward hb.1 hb.2 (trajectory_property hb hz).2)
  first := fun t => by simpa [trace] using (marks_unscaled b (trajectory b z t)).1
  second := fun t => by simpa using (marks_unscaled b (trajectory b z t)).2

theorem shifted (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) (hl : 0 < l) :
    Actual b z (scaledChart b l) l
      (fun t => liftPt (unshift b l (Entry.encode (trajectory b z t)))) where
  pos := hl
  flow := scaled_path hb.1 hl.ne' (Entry.encode_forward hb.1 hb.2 (trajectory_property hb hz).2)
  first := fun t => (marks_scaled hb.1 hl.ne' (trajectory b z t)).1
  second := fun t => (marks_scaled hb.1 hl.ne' (trajectory b z t)).2

variable (d : Actual b z c l y)
include d
theorem value (p : ℝ) : |trace b z p| = l*‖c.field (y p) 1‖ := by
  simpa only [norm_mul,Complex.norm_real,Real.norm_of_nonneg d.pos.le,Real.norm_eq_abs]
    using (congrArg norm (d.first p)).symm

theorem curvature (t : ℝ) : bend b (trajectory b z t) = l*(c.accel (y t) 1).re := by
  simpa only [Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero]
    using (congrArg Complex.re (d.second t)).symm

theorem time_eq (v : TimeTube c (y p) r M w k) (past : 0 ≤ p-r)
    {t : ℝ} (ht : t ∈ Icc (p-r) (p+r)) : endAt c (y p) (↑(t-p)) = y t := by
  have step : ‖((t-p:ℝ):ℂ)‖ ≤ r := by
    rw [Complex.norm_real,Real.norm_eq_abs,abs_le]
    constructor <;> linarith only [ht.1,ht.2]
  simpa using v.real_end step d.flow (t:=p) (by linarith [v.pos])
    (by linarith only [ht.1,past]) rfl

theorem bending (v : TimeTube c (y p) r M w k) (past : 0 ≤ p-r)
    (pm : 0 ≤ M) {t : ℝ} (ht : t ∈ Icc (p-r) (p+r)) :
    bend b (trajectory b z t) ≤ l*((c.accel (y p) 1).re + r*M) := by
  have step : ‖((t-p:ℝ):ℂ)‖ ≤ r := by
    rw [Complex.norm_real,Real.norm_eq_abs,abs_le]
    constructor <;> linarith only [ht.1,ht.2]
  have e := (Complex.re_le_norm _).trans (v.closed_variation pm step)
  rw [d.time_eq v past ht,Complex.sub_re] at e
  rw [d.curvature]
  exact mul_le_mul_of_nonneg_left (by linarith only [e]) d.pos.le

theorem bracket {S : Set Coord} (v : TimeTube c (y p) r M w k)
    (past : 0 < p-r) (pm : 0 ≤ M) (slope : (c.accel (y p) 1).re ≤ -m)
    (strict : r*M < m) (small : ‖c.field (y p) 1‖ < r*(m-r*M))
    (readout : ∀ t ∈ Icc (p-r) (p+r), (∀ j, ‖y t j-y p j‖ ≤ r*w j) →
      c.field (y t) 1 = 0 → read b (trajectory b z t) ∈ S) : Bracket b z p r S := by
  refine ⟨v.pos,past,⟨l*(m-r*M),mul_pos d.pos (sub_pos.mpr strict),?_,?_⟩,?_⟩
  · rw [d.value]
    exact (mul_lt_mul_of_pos_left small d.pos).trans_eq (by ring)
  · intro t ht
    apply (d.bending v past.le pm ht).trans
    have l0 := mul_le_mul_of_nonneg_left slope d.pos.le
    linarith only [l0]
  · intro t ht zero
    have step : ‖((t-p:ℝ):ℂ)‖ ≤ r := by
      rw [Complex.norm_real,Real.norm_eq_abs,abs_le]
      constructor <;> linarith only [ht.1,ht.2]
    have state := (v.endpoint step).1
    rw [d.time_eq v past.le ht] at state
    apply readout t ht state
    have eq := d.first t
    rw [zero,Complex.ofReal_zero] at eq
    exact (mul_eq_zero.mp eq).resolve_left (Complex.ofReal_ne_zero.mpr d.pos.ne')

theorem fall (v : TimeTube c (y p) r M w k) (past : 0 ≤ p-r) (pm : 0 ≤ M)
    (slope : (c.accel (y p) 1).re + r*M < 0) (wide : 0.00199 ≤ r)
    {t : ℝ} (ht : |t-p| ≤ 0.00199) : bend b (trajectory b z t) < 0 := by
  obtain ⟨a,e⟩ := abs_le.mp (ht.trans wide)
  exact (d.bending v past pm ⟨by linarith only [a],by linarith only [e]⟩).trans_lt
    (mul_neg_of_pos_of_neg d.pos slope)

end Actual
end
end AGlob.Basin.Peak.Comparison

/-! Transferring a complex enclosure to a real row on a chord.
The real and complex clocks agree by strict decrease in the real bracket. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

theorem Actual.identified {b l p r M : ℝ} {w k : Vec} {z : State} {c : Chart}
    {y : ℝ → CVec} {u : ℂ} {S : Set Coord} (d : Actual b z c l y)
    (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z)
    (br : Bracket b z p r S) (v : TimeTube c (y p) r M w k)
    (small : ‖u‖ < r) (real : u.im = 0) (hit : c.field (endAt c (y p) u) 1 = 0) :
    endAt c (y p) u = y (delay b z p r) := by
  have eq : (u.re:ℂ) = u := by simpa only [real,Complex.ofReal_zero,zero_mul,add_zero] using Complex.re_add_im u
  have mag : |u.re| ≤ r := (Complex.abs_re_le_norm _).trans small.le
  have time : p+u.re ∈ Icc (p-r) (p+r) := by
    obtain ⟨a,e⟩ := abs_le.mp mag
    exact ⟨by linarith only [a],by linarith only [e]⟩
  have cmp := d.time_eq v br.past.le time
  rw [add_sub_cancel_left,eq] at cmp
  rw [cmp] at hit ⊢
  have zero : trace b z (p+u.re) = 0 := by
    apply Complex.ofReal_eq_zero.mp
    rw [←d.first,hit,mul_zero]
  have chosen := br.chosen hb hz
  have same := (br.zeroBox hb hz).anti.injOn time (Ioo_subset_Icc_self chosen.1)
    (zero.trans chosen.2.symm)
  exact congrArg y same

/-- Agreement requested only of the readout in the real coordinate
system. No equation identifying the complex event is assumed. -/
def ReadReal (f : ℝ → ℝ) (u : ℝ) (r : ℝ) (c : Chart) (x : CVec) (Y : CVec → ℂ) : Prop :=
  ∃ (b l p : ℝ) (z : State) (S : Set Coord) (y : ℝ → CVec), b ∈ Ioo (0:ℝ) 1 ∧
    InNonnegOrthant z ∧ Actual b z c l y ∧ Bracket b z p r S ∧ x = y p ∧
    f u = (Y (y (delay b z p r))).re

def inflated (o : ℂ) (R r : ℝ) (x : ℂ → CVec) (w : Vec) (y : ℂ → CVec) :=
  ∀ z ∈ closedBall o R, ∀ i, ‖y z i - x z i‖ ≤ r*w i

structure RowData (f : ℝ → ℝ) (l t : ℝ) where
  R : ℝ
  r : ℝ
  m : ℝ
  M : ℝ
  a : ℝ
  ε : ℝ
  c : ℂ → Chart
  x : ℂ → CVec
  w : Vec
  k : Vec
  Y : ℂ → CVec → ℂ
  P : ℂ → ℂ
  d : ℂ
  pos : 0 < R
  checks : Locate t R r m M a c x w k
  output : ∀ y, DiffContOnCl ℂ y (ball (t:ℂ) R) → inflated t R r x w y →
    DiffContOnCl ℂ (fun z => Y z (y z)) (ball (t:ℂ) R)
  poly : DiffContOnCl ℂ P (ball (t:ℂ) R)
  deriv : HasDerivAt P d (t:ℂ)
  error : ∀ z ∈ sphere (t:ℂ) R, ∀ y : CVec, (∀ j, ‖y j - x z j‖ ≤ r*w j) → ‖Y z y-P z‖ ≤ ε
  small : |d.re| + ε/R < 1
  represents : ∀ u ∈ Icc (0:ℝ) l, (u:ℂ) ∈ closedBall (t:ℂ) R → ReadReal f u r (c u) (x u) (Y u)

namespace RowData
variable {f : ℝ → ℝ} {l t : ℝ} (h : RowData f l t)
include h

theorem newtonRow : Nonempty (NewtonRow f l t) := by
  obtain ⟨ρ,p,lt,room⟩ := smaller_radius h.checks.pos h.checks.room
  let Y := fun z u => h.Y z (endAt (h.c z) (h.x z) u)
  have out : OnGraphs t h.R ρ Y := by
    intro u hu
    have le : ∀ z ∈ closedBall (t:ℂ) h.R, ‖u z‖ ≤ h.r :=
      fun z hz => (hu.bound z hz).trans lt.le
    exact h.output _ (correction h.checks.chart h.checks.input h.checks.tube hu.regular le)
      (fun z hz => ((h.checks.tube z hz).endpoint (le z hz)).1)
  refine ⟨⟨h.R,ρ,h.m,h.M,h.a,h.ε,event h.c h.x,eventSlope h.c h.x,eventNext h.c h.x,Y,h.P,
    h.d,h.pos,h.checks.newton p lt room,h.checks.symmetry lt.le,out,h.poly,h.deriv,?_,h.small,?_⟩⟩
  · intro z hz u small _
    exact h.error z hz _ (((h.checks.tube z (sphere_subset_closedBall hz)).endpoint
      (small.trans lt).le).1)
  · intro v hv hz u small real hit _
    obtain ⟨b,l',p',z,S,y,hb,hz',actual,br,defx,rep⟩ := h.represents v hv hz
    have tu := h.checks.tube v hz
    unfold event at hit
    unfold Y
    rw [defx] at tu hit ⊢
    rw [actual.identified hb hz' br tu (small.trans lt) real hit]
    exact rep

end RowData
end
end AGlob.Basin.Peak.Comparison

/-! A certificate chain with no flow data as input. Each step is local.
The error region can be enlarged or reindexed between steps. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

def StepProof (c : Chart) (dt : ℂ) (A B : Set CVec) (M : ℝ) : Prop :=
  ∃ (ι : Type) (fin : Fintype ι), letI := fin
    ∃ (V W : ι → Vec) (out : Vec) (X : ℕ → CVec) (E : Coefficients) (b : Budget) (e : ℝ),
      Certificate c dt X E b e ∧
      (∀ i, cost X b i ≤ M) ∧ (∀ j, width V j ≤ b.input j) ∧
      (∀ j i, ∃ p : Fin 4 → ℝ, (∀ k, |E.endpoint i k*V j k-p k| ≤ e) ∧ W j i = ∑ k, p k) ∧
      (∀ i, b.radius i + Fintype.card ι * (4*e) ≤ out i) ∧
      A ⊆ region (X 0) V ∧
      region (∑ l ∈ Finset.range 16,X l) (Sum.elim W (box out)) ⊆ B

theorem StepProof.bounded {c : Chart} {dt : ℂ} {A B : Set CVec} {M : ℝ}
    (h : StepProof c dt A B M) (pm : 0 ≤ M) :
    ∀ x ∈ A, ∃ y : ℝ → CVec, y 0 = x ∧ Solves c dt y 1 ∧ y 1 ∈ B ∧
      ∀ t ∈ Icc (0:ℝ) 1, ‖y t‖ ≤ M := by
  obtain ⟨ι,fin,V,W,out,X,E,b,e,v,small,cv,roundoff,charge,start,finish⟩ := h
  let _ := fin
  intro x hx
  have x0 := start hx
  obtain ⟨y,init,d,f⟩ := v.integrate cv roundoff charge x x0
  change hull V (x-X 0) at x0
  refine ⟨y,init,d,finish f,?_⟩
  intro t ht
  apply finite_cap v pm small _ d ht
  intro i
  rw [init]
  exact (x0.width_bound i).trans (cv i)

inductive RealTrack (c : Chart) (A : Set CVec) : ℝ → Set CVec → Prop where
  | start : RealTrack c A 0 A
  | next {t h M : ℝ} {B D : Set CVec} :
      RealTrack c A t B → 0 ≤ t+h → 0 ≤ M → StepProof c (h:ℂ) B D M → RealTrack c A (t+h) D

theorem RealTrack.route {c : Chart} {A B : Set CVec} {t : ℝ} (h : RealTrack c A t B) :
    Route c A t B := by
  induction h with
  | start => exact .start
  | next _ time pm step ih =>
    refine .next ih time ?_
    intro x hx
    obtain ⟨y,d,s,u,_⟩ := step.bounded pm x hx
    exact ⟨y,d,s,u⟩

inductive RawFlight (a : ℂ) (r : ℝ) (c : ℂ → Chart) (A : ℂ → Set CVec) :
    List (ℂ → ℂ) → (ℂ → Set CVec) → Prop where
  | start : RawFlight a r c A [] A
  | advance {B D : ℂ → Set CVec} {dt : ℂ → ℂ} {l : List (ℂ → ℂ)} {M : ℝ} :
      RawFlight a r c A l B → DiffContOnCl ℂ dt (ball a r) → 0 ≤ M →
      (∀ z ∈ closedBall a r, StepProof (c z) (dt z) (B z) (D z) M) →
      RawFlight a r c A (dt :: l) D

variable {a : ℂ} {r : ℝ} {c : ℂ → Chart} {A B : ℂ → Set CVec}
  {l : List (ℂ → ℂ)} {x y : ℂ → CVec}

theorem RawFlight.valid (h : RawFlight a r c A l B) (reg : RegularChart c (ball a r)) :
    Flight a r c A l B := by
  induction h with
  | start => exact .start
  | advance _ d pm p ih =>
    exact .advance ih (reg.change d) ⟨_,pm,fun z hz => (p z hz).bounded pm⟩

theorem Analytic.Chain.symmetric (h : Chain a r c x l y) {u : ℂ}
    (re : RealField (c u)) (d : conjugate (x u) = x u)
    (hs : ∀ dt ∈ l, starRingEnd ℂ (dt u) = dt u) (hu : u ∈ closedBall a r) :
    conjugate (y u) = y u := by
  induction h with
  | start => exact d
  | @advance p q dt l _ link ih =>
    obtain ⟨v,h0,dv,h1⟩ := link u hu
    have real := hs dt (by simp)
    have init : conjugate (v 0) = v 0 := by
      rw [h0,ih (fun g hg => hs g (List.mem_cons_of_mem _ hg))]
    have cv : Solves (c u) (dt u) (fun s => conjugate (v s)) 1 := by
      intro s h i
      apply (dv s h i).star.congr_deriv
      simp only [Complex.star_def,map_mul,real]
      rw [re _]
      rfl
    rw [←h1]
    exact cv.unique dv init (right_mem_Icc.mpr zero_le_one)

end
end AGlob.Basin.Peak.Comparison

/-! Local data for a real input. All the inequalities use only states,
coefficients, parameters and bounds on the vector field. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

inductive Units where
  | plain
  | centered (l : ℝ) (positive : 0 < l)

namespace Units
def chart (a : Units) (b : ℝ) : Chart :=
  match a with
  | .plain => unscaledChart b
  | .centered l _ => scaledChart b l

def coord (a : Units) (b : ℝ) (z : State) : CVec :=
  match a with
  | .plain => liftPt (Entry.encode z)
  | .centered l _ => liftPt (unshift b l (Entry.encode z))

def factor (a : Units) : ℝ :=
  match a with
  | .plain => 1
  | .centered l _ => l

theorem actual (a : Units) {b : ℝ} {z : State} (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) :
    Actual b z (a.chart b) a.factor (fun t => a.coord b (trajectory b z t)) := by
  cases a with
  | plain => exact Actual.ordinary hb hz
  | centered _ p => exact Actual.shifted hb hz p

theorem real (a : Units) (b : ℝ) : RealField (a.chart b) := by
  intro y
  funext i
  cases a <;> fin_cases i <;>
    simp [chart,unscaledChart,scaledChart,Chart.field,Chart.form,conjugate]

end Units

structure BoxCheck (b : ℝ) (z : State) (p r : ℝ) (S : Set Coord) where
  units : Units
  A : Set CVec
  B : Set CVec
  M : ℝ
  m : ℝ
  w : Vec
  k : Vec
  init : units.coord b z ∈ A
  path : RealTrack (units.chart b) A p B
  past : 0 < p-r
  nonneg : 0 ≤ M
  tube : ∀ x ∈ B, TimeTube (units.chart b) x r M w k
  strict : r*M < m
  slope : ∀ x ∈ B, ((units.chart b).accel x 1).re ≤ -m
  small : ∀ x ∈ B, ‖(units.chart b).field x 1‖ < r*(m-r*M)
  image : ∀ x ∈ B, ∀ v : State, (∀ i, ‖units.coord b v i - x i‖ ≤ r*w i) → read b v ∈ S

namespace BoxCheck
variable {b p r : ℝ} {z : State} {S : Set Coord} (h : BoxCheck b z p r S)
  (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z)

def Guard : Prop :=
  ∀ x ∈ h.B, ∀ y : CVec, (∀ i, ‖y i-x i‖ ≤ r*h.w i) →
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube (h.units.chart b) y ρ M w k ∧ ((h.units.chart b).accel y 1).re + ρ*M < 0

include h hb hz
theorem landing : h.units.coord b (trajectory b z p) ∈ h.B := by
  apply (h.path.route.sound (h.units.actual hb hz).flow _).2
  rw [(trajectory_property hb hz).1]
  exact h.init

theorem bracket : Bracket b z p r S := by
  have x := h.landing hb hz
  exact (h.units.actual hb hz).bracket (h.tube _ x) h.past h.nonneg (h.slope _ x)
    h.strict (h.small _ x) (fun _ _ d _ => h.image _ x _ d)

theorem fall (g : h.Guard) (past : 1 ≤ p-r) {s t : ℝ} (hs : s ∈ Ioo (p-r) (p+r))
    (ht : |t-s| ≤ 0.00199) : bend b (trajectory b z t) < 0 := by
  have x := h.landing hb hz
  have d := h.units.actual hb hz
  have step : ‖((s-p:ℝ):ℂ)‖ ≤ r := by
    rw [Complex.norm_real,Real.norm_eq_abs,abs_le]
    constructor <;> linarith only [hs.1,hs.2]
  have mag := ((h.tube _ x).endpoint step).1
  rw [d.time_eq (h.tube _ x) h.past.le (Ioo_subset_Icc_self hs)] at mag
  obtain ⟨ρ,M,w,k,wide,capped,pos,u,neg⟩ := g _ x _ mag
  exact d.fall u (by linarith only [past,hs.1,capped]) pos neg wide ht

end BoxCheck

def Direct (b : ℝ) (z : State) (S : Set Coord) := ∃ p r : ℝ, Nonempty (BoxCheck b z p r S)

theorem Direct.delivers {b : ℝ} {z : State} {S : Set Coord} (h : Direct b z S)
    (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z) : Delivers b z S := by
  obtain ⟨p,r,⟨d⟩⟩ := h
  exact ⟨p,r,d.bracket hb hz⟩

end
end AGlob.Basin.Peak.Comparison

/-! A complex line test built from step certificates. All data refer
to the initial chart, the step polynomials or the final enclosure. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

structure ChordData (φ : Coord → ℝ) (b : ℝ) (z : ℝ → State) (p : ℝ → ℝ) (r l t : ℝ) where
  R : ℝ
  m : ℝ
  M : ℝ
  a : ℝ
  ε : ℝ
  c : ℂ → Chart
  x : ℂ → CVec
  A : ℂ → Set CVec
  B : ℂ → Set CVec
  steps : List (ℂ → ℂ)
  w : Vec
  k : Vec
  Y : ℂ → CVec → ℂ
  P : ℂ → ℂ
  d : ℂ
  pos : 0 < R
  time : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  chart : RegularChart c (ball (t:ℂ) R)
  input : Family t R A x
  flight : RawFlight t R c A steps B
  tube : ∀ u ∈ closedBall (t:ℂ) R, ∀ v ∈ B u, TimeTube (c u) v r M w k
  value : ∀ u ∈ closedBall (t:ℂ) R, ∀ v ∈ B u, ‖(c u).field v 1‖ ≤ a
  center : ∀ u ∈ closedBall (t:ℂ) R, ∀ v ∈ B u, ((c u).accel v 1).re ≤ -m
  real : ∀ u : ℝ, (u:ℂ) ∈ closedBall (t:ℂ) R →
    RealField (c u) ∧ conjugate (x u) = x u ∧ ∀ dt ∈ steps, starRingEnd ℂ (dt u) = dt u
  output : ∀ y : ℂ → CVec, DiffContOnCl ℂ y (ball (t:ℂ) R) →
    (∀ u ∈ closedBall (t:ℂ) R, ∃ v ∈ B u, ∀ j, ‖y u j-v j‖ ≤ r*w j) →
    DiffContOnCl ℂ (fun u => Y u (y u)) (ball (t:ℂ) R)
  poly : DiffContOnCl ℂ P (ball (t:ℂ) R)
  deriv : HasDerivAt P d (t:ℂ)
  error : ∀ u ∈ sphere (t:ℂ) R, ∀ v ∈ B u, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → ‖Y u y-P u‖ ≤ ε
  small : |d.re| + ε/R < 1
  represents : ∀ u ∈ Icc (0:ℝ) l, (u:ℂ) ∈ closedBall (t:ℂ) R →
    ∃ units : Units, c u = units.chart b ∧ x u = units.coord b (z u) ∧ Ends u steps (p u) ∧
      ∀ v : State, φ (read b v) = (Y u (units.coord b v)).re

namespace ChordData
variable {φ : Coord → ℝ} {b r l t : ℝ} {z : ℝ → State} {p : ℝ → ℝ}
  (h : ChordData φ b z p r l t)
include h

theorem row {S : Set Coord} (hb : b ∈ Ioo (0:ℝ) 1)
    (test : ∀ u ∈ Icc (0:ℝ) l, InNonnegOrthant (z u) ∧ Bracket b (z u) (p u) r S) :
    Nonempty (NewtonRow (fun u => φ (atPeak b (z u) (p u) r)) l t) := by
  obtain ⟨y,hy,ch⟩ := (h.flight.valid h.chart).image h.input
  have loc : Locate t h.R r h.m h.M h.a h.c y h.w h.k := by
    refine ⟨h.time,h.slope,h.second,h.initial,h.strict,h.room,h.chart,hy.1,
      fun u hu => h.tube u hu _ (hy.2 _ hu),fun u hu => h.value u hu _ (hy.2 _ hu),
      fun u hu => h.center u hu _ (hy.2 _ hu),?_⟩
    intro u hu
    obtain ⟨re,dx,ds⟩ := h.real _ hu
    exact ⟨re,ch.symmetric re dx ds hu⟩
  apply RowData.newtonRow
  refine ⟨h.R,r,h.m,h.M,h.a,h.ε,h.c,y,h.w,h.k,h.Y,h.P,h.d,h.pos,loc,?_,h.poly,h.deriv,?_,h.small,?_⟩
  · intro v dv inflation
    exact h.output v dv (fun u hu => ⟨y u,hy.2 _ hu,inflation u hu⟩)
  · intro u hu
    exact h.error u hu _ (hy.2 u (sphere_subset_closedBall hu))
  · intro u hu hu'
    obtain ⟨pos,br⟩ := test u hu
    obtain ⟨units,cfg,init,time,φv⟩ := h.represents u hu hu'
    have ac : Actual b (z u) (h.c u) units.factor
        (fun s => units.coord b (trajectory b (z u) s)) := by
      rw [cfg]
      exact units.actual hb pos
    have begin_at : units.coord b (trajectory b (z u) 0) = h.x u := by
      rw [(trajectory_property hb pos).1,init]
    have eq := (ch.real time hu' ac.flow begin_at).2
    exact ⟨b,units.factor,p u,z u,S,_,hb,pos,ac,br,eq.symm,φv _⟩

end ChordData

end
end AGlob.Basin.Peak.Comparison

/-! Convex tiles, real-input checks and weighted lines. Each local
affine segment stays inside the same tile, including both endpoints. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

variable {b : ℝ} {B : Band} {u v : Coord} {t l : ℝ}

theorem chord_inside {D : Set Input} (hc : Convex ℝ D)
    (hu : (b,u) ∈ D) (hv : (b,v) ∈ D) (hl : 0 < l) (ht : t ∈ Icc (0:ℝ) l) :
    (b,chord u v l t) ∈ D := by
  have a : 0 ≤ t/l := div_nonneg ht.1 hl.le
  have a' : 0 ≤ 1 - t/l := sub_nonneg.mpr (div_le_one_of_le₀ ht.2 hl.le)
  have w := hc hu hv a' a (sub_add_cancel _ _)
  change ((1-t/l)*b+(t/l)*b,(1-t/l) • u + (t/l) • v) ∈ D at w
  have eq : (1-t/l) • u + (t/l) • v = chord u v l t := by
    rw [chord,sub_smul,one_smul,smul_sub]
    abel
  rwa [←add_mul,sub_add_cancel,one_mul,eq] at w

structure TileCheck (B : Band) where
  box : Set Input
  closed : IsClosed box
  convex : Convex ℝ box
  p : Input → ℝ
  r : ℝ
  cont : ContinuousOn p (live box)
  start : ∀ v ∈ live box, v.2 ∈ B.rect ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2
  time : ∀ v ∈ live box, 1 ≤ p v-r
  test : ∀ v ∈ live box, ∃ d : BoxCheck v.1 (startAt v) (p v) r B.middle, d.Guard

namespace TileCheck
variable (a : TileCheck B)

theorem admissible {x : Input} (hx : x ∈ live a.box) : InNonnegOrthant (startAt x) :=
  put_nn hx.2 (B.amp_pos (a.start x hx).1) (a.start x hx).2.1 (a.start x hx).2.2

def data : PatchData B where
  box := a.box
  closed := a.closed
  convex := a.convex
  p := a.p
  r := a.r
  cont := a.cont
  start := a.start
  time := a.time
  test := fun x hx => (a.test x hx).choose.bracket hx.2 (a.admissible hx)
  fall := fun x hx _ hs _ _ ht => (a.test x hx).choose.fall hx.2 (a.admissible hx)
    (a.test x hx).choose_spec (a.time _ hx) hs ht

def side (φ : Coord → ℝ) (b : ℝ) (u v : Coord) (l : ℝ) : Prop :=
  ∀ t ∈ Icc (0:ℝ) l, Nonempty (ChordData φ b (fun s => startAt (b,chord u v l s))
    (fun s => a.p (b,chord u v l s)) a.r l t)

def edges (w : Coord ≃L[ℝ] Coord) (b : ℝ) (u v : Coord) : Prop :=
  let l := dist (w u) (w v)
  a.side (fun x => (w x).1) b u v l ∧
  a.side (fun x => (w x).2.1) b u v l ∧
  a.side (fun x => (w x).2.2) b u v l

theorem segment (hb : b ∈ Ioo (0:ℝ) 1) (hu : (b,u) ∈ a.box) (hv : (b,v) ∈ a.box)
    (hl : 0 < l) {φ : Coord → ℝ} (h : a.side φ b u v l) :
    NewtonSegment (fun t => φ (a.data.value (b,chord u v l t))) l := by
  intro t ht
  apply (h t ht).some.row (S:=B.middle) hb
  intro s hs
  have hw : (b,chord u v l s) ∈ live a.box := ⟨chord_inside a.convex hu hv hl hs,hb⟩
  exact ⟨a.admissible hw,a.data.test _ hw⟩

theorem lines {w : Coord ≃L[ℝ] Coord} (hb : b ∈ Ioo (0:ℝ) 1)
    (hu : (b,u) ∈ a.box) (hv : (b,v) ∈ a.box) (ne : u ≠ v) (h : a.edges w b u v) :
    NewtonLines (fun x => a.data.value (b,x)) w u v := by
  have hl := dist_pos.mpr (w.injective.ne ne)
  exact ⟨a.segment hb hu hv hl h.1,a.segment hb hu hv hl h.2.1,a.segment hb hu hv hl h.2.2⟩

end TileCheck

end
end AGlob.Basin.Peak.Comparison

/-! The complete reduction to initial charts, time-step certificates,
tube bounds, polynomial line checks and a finite covering. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

variable {b : ℝ} {B : Band}

structure CoverCheck (b : ℝ) (B : Band) where
  tiles : Set (TileCheck B)
  finite : tiles.Finite
  weight : Coord ≃L[ℝ] Coord
  covers : ∀ u ∈ B.rect, ∃ p ∈ tiles, (b,u) ∈ p.box
  test : ∀ p ∈ tiles, ∀ u ∈ B.rect, (b,u) ∈ p.box → ∀ v ∈ B.rect, (b,v) ∈ p.box →
    u ≠ v → p.edges weight b u v
  corners : ∀ p ∈ tiles, ∀ q ∈ tiles, p ≠ q → (live p.box ∩ live q.box).Nonempty →
    ∃ a ∈ live p.box ∩ live q.box, |p.p a-q.p a|+p.r+q.r ≤ 0.00191

def CoverCheck.data (c : CoverCheck b B) (hb : b ∈ Ioo (0:ℝ) 1) : CoverData b B where
  tiles := TileCheck.data '' c.tiles
  finite := c.finite.image _
  weight := c.weight
  covers := by
    intro u hu
    obtain ⟨p,hp,e⟩ := c.covers u hu
    exact ⟨p.data,mem_image_of_mem _ hp,e⟩
  test := by
    rintro _ ⟨p,hp,rfl⟩ u hu pu v hv pv ne
    exact p.lines hb pu pv ne (c.test p hp u hu pu v hv pv ne)
  corners := by
    rintro _ ⟨p,hp,rfl⟩ _ ⟨q,hq,rfl⟩ ne w
    exact c.corners p hp q hq (fun e => ne (congrArg _ e)) w

structure ProgressCheck (b : ℝ) (B : Band) : Prop where
  lower : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → u.1 < B.l →
    Direct b (put b u) {v ∈ B.wide | 1.00000005 < v.1/u.1 ∧ v.1 < B.h}
  upper : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → B.h < u.1 →
    Direct b (put b u) {v ∈ B.wide | B.l < v.1 ∧ v.1/u.1 < 0.99999995}
  intermediate : ∀ u ∈ entry b, InNonnegOrthant (put b u) →
    u ∈ B.wide ∨ Direct b (put b u) B.wide
  trough : ∀ z, TroughPoint b z → Direct b (physical b z) (entry b)
  upward : ∀ z, UpPoint b z → Direct b (physical b z) (entry b)

theorem ProgressCheck.data (d : ProgressCheck b B) (hb : b ∈ Ioo (0:ℝ) 1) :
    ProgressData b B where
  lower := fun u a n h => (d.lower u a n h).delivers hb n
  upper := fun u a n h => (d.upper u a n h).delivers hb n
  intermediate := fun u a n => (d.intermediate u a n).imp_right fun h => h.delivers hb n
  trough := fun z h => (d.trough z h).delivers hb (low_nn hb h)
  upward := fun z h => (d.upward z h).delivers hb (up_nn hb h)

/-- The remaining hypotheses concern arithmetic and input geometry.
No exact flow, initial value solver, event time or return map appears. -/
def VerifiedBoxes : Prop :=
  ∀ r ∈ rows, ∀ h : Good r, ∀ b : ℝ, 0.87899 ≤ b → b < 1 → r.covers b →
    Nonempty (CoverCheck b (r.band h)) ∧ ProgressCheck b (r.band h)

theorem VerifiedBoxes.estimates (d : VerifiedBoxes) : FlowEstimates := by
  intro r hr hr' b lo hi cut
  obtain ⟨⟨c⟩,p⟩ := d r hr hr' b lo hi cut
  have hb : b ∈ Ioo (0:ℝ) 1 := ⟨lt_of_lt_of_le (by norm_num) lo,hi⟩
  exact ⟨⟨c.data hb⟩,p.data hb⟩

theorem VerifiedBoxes.events (d : VerifiedBoxes) : LocalEvents := d.estimates.events

end
end AGlob.Basin.Peak.Comparison

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
theorem wide_of_certificates (d : Comparison.VerifiedBoxes) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_estimates d.estimates
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Comparison.Locate.newton
#print axioms AGlob.Basin.Peak.Comparison.Locate.find
#print axioms AGlob.Basin.Peak.Comparison.marks_unscaled
#print axioms AGlob.Basin.Peak.Comparison.marks_scaled
#print axioms AGlob.Basin.Peak.Comparison.Actual.bracket
#print axioms AGlob.Basin.Peak.Comparison.Actual.fall
#print axioms AGlob.Basin.Peak.Comparison.Actual.identified
#print axioms AGlob.Basin.Peak.Comparison.RowData.newtonRow
#print axioms AGlob.Basin.Peak.Comparison.StepProof.bounded
#print axioms AGlob.Basin.Peak.Comparison.RealTrack.route
#print axioms AGlob.Basin.Peak.Comparison.RawFlight.valid
#print axioms AGlob.Basin.Peak.Comparison.Analytic.Chain.symmetric
#print axioms AGlob.Basin.Peak.Comparison.Units.actual
#print axioms AGlob.Basin.Peak.Comparison.Units.real
#print axioms AGlob.Basin.Peak.Comparison.BoxCheck.bracket
#print axioms AGlob.Basin.Peak.Comparison.BoxCheck.fall
#print axioms AGlob.Basin.Peak.Comparison.Direct.delivers
#print axioms AGlob.Basin.Peak.Comparison.ChordData.row
#print axioms AGlob.Basin.Peak.Comparison.chord_inside
#print axioms AGlob.Basin.Peak.Comparison.TileCheck.data
#print axioms AGlob.Basin.Peak.Comparison.TileCheck.lines
#print axioms AGlob.Basin.Peak.Comparison.CoverCheck.data
#print axioms AGlob.Basin.Peak.Comparison.ProgressCheck.data
#print axioms AGlob.Basin.Peak.Comparison.VerifiedBoxes.estimates
#print axioms AGlob.Basin.Peak.Comparison.VerifiedBoxes.events
#print axioms AGlob.Basin.Peak.wide_of_certificates
```

### File `AASGrid`

```lean
/-
The signed arithmetic and Taylor models of grid.hpp in desk #17917.
By @0thomas with Codex (GPT-6).

Main results in AGlob.Basin.Peak.Grid include down_eq, quotient_eq,
product_widths, quotient_widths, checked_accumulation and checked_inverse.
Theorems use mathematical integers. There is no assumption of exact
floating-point operations. Matching these definitions with the source,
including signed shift and range checks, and replaying the full numerical
calculation are still external tasks.
-/
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

set_option format.width 180

/-! Exact-integer counterparts of the signed arithmetic in grid.hpp.
Low limbs denote the nonnegative remainder modulo 2^40. Arithmetic right
shifts are Euclidean divisions by the corresponding power of two. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

def scale : ℤ := 2^80
def limb : ℤ := 2^40
def radix : ℤ := 2^20

theorem scale_pos : 0 < scale := by decide
theorem radix_pos : 0 < radix := by decide

def product (B x y : ℤ) : ℤ :=
  let a := x / B
  let b := y / B
  let u := x % B
  let v := y % B
  a*b+(a*v+u*b+(u*v)/B)/B

theorem split_product (B : ℤ) (h : 0 < B) (x y : ℤ) :
    product B x y = x*y/(B*B) := by
  have aux (a b u v : ℤ) :
      a*b+(a*v+u*b+(u*v)/B)/B = (u+B*a)*(v+B*b)/(B*B) := by
    have e : (u+B*a)*(v+B*b) = u*v+B*(a*v+u*b+B*(a*b)) := by ring
    rw [e,←Int.ediv_ediv_of_nonneg h.le,Int.add_mul_ediv_left _ _ h.ne',
      ←add_assoc,Int.add_mul_ediv_left _ _ h.ne',add_comm (u*v/B),add_comm _ (a*b)]
  unfold product
  simp only [aux,Int.emod_add_mul_ediv]

def down (x y : ℤ) := product limb x y
def up (x y : ℤ) := -down (-x) y

theorem down_eq (x y : ℤ) : down x y = x*y/scale := split_product limb (by decide) x y

theorem up_eq (x y : ℤ) : up x y = -(-(x*y)/scale) := by
  rw [up,down_eq,neg_mul]

def smaller (a d : ℤ) := if 0 ≤ a then a/d else -((-a+d-1)/d)

theorem smaller_eq (a : ℤ) {d : ℤ} (h : 0 < d) : smaller a d = a/d := by
  unfold smaller
  split
  · rfl
  · have l := Int.ediv_mul_le (-a+d-1) h.ne'
    have r := Int.lt_ediv_add_one_mul_self (-a+d-1) h
    apply le_antisymm
    · apply (Int.le_ediv_iff_mul_le h).mpr
      rw [add_mul,one_mul] at r
      rw [neg_mul]
      omega
    · apply Int.le_of_lt_add_one
      apply (Int.ediv_lt_iff_lt_mul h).mpr
      rw [add_mul,one_mul,neg_mul]
      omega

def digits (k y : ℤ) : ℕ → ℤ → ℤ → ℤ × ℤ
  | 0,q,r => (q,r)
  | n+1,q,r => digits k y n (q*k+r*k/y) (r*k%y)

theorem digit_spec (k : ℤ) {y : ℤ} (hy : 0 < y) (n : ℕ) {q r : ℤ}
    (l : 0 ≤ r) (u : r < y) :
    let t := digits k y n q r
    (q*y+r)*k^n = t.1*y+t.2 ∧ 0 ≤ t.2 ∧ t.2 < y := by
  induction n generalizing q r with
  | zero => simpa [digits] using And.intro l u
  | succ n ih =>
    obtain ⟨eq,a,b⟩ := ih (q:=q*k+r*k/y) (Int.emod_nonneg (r*k) hy.ne')
      (Int.emod_lt_of_pos (r*k) hy)
    refine ⟨?_,a,b⟩
    rw [digits,←eq,add_mul (q*k),add_assoc (q*k*y),Int.ediv_mul_add_emod]
    ring

def quotient (x y : ℤ) : ℤ :=
  let t := digits radix y 4 (|x|/y) (|x|%y)
  if x < 0 then -t.1 - (if t.2 = 0 then 0 else 1) else t.1

theorem quotient_eq (x : ℤ) {y : ℤ} (hy : 0 < y) : quotient x y = x*scale/y := by
  let t := digits radix y 4 (|x|/y) (|x|%y)
  have hs : |x| *scale = t.1*y+t.2 ∧ 0 ≤ t.2 ∧ t.2 < y := by
    have v := digit_spec radix hy 4 (q:=|x|/y) (Int.emod_nonneg |x| hy.ne')
      (Int.emod_lt_of_pos |x| hy)
    rw [Int.ediv_mul_add_emod] at v
    exact v
  obtain ⟨eq,l,u⟩ := hs
  change (if x < 0 then -t.1 - (if t.2 = 0 then 0 else 1) else t.1) = x*scale/y
  split
  next neg =>
    rw [abs_of_neg neg,neg_mul] at eq
    split
    next rem =>
      rw [rem,add_zero] at eq
      rw [sub_zero,eq_comm]
      apply Int.ediv_eq_of_eq_mul_left hy.ne'
      rw [neg_mul,←eq,neg_neg]
    next rem =>
      apply le_antisymm
      · apply (Int.le_ediv_iff_mul_le hy).mpr
        rw [sub_mul,neg_mul,one_mul]
        omega
      · apply Int.le_of_lt_add_one
        apply (Int.ediv_lt_iff_lt_mul hy).mpr
        rw [sub_add_cancel,neg_mul]
        omega
  next hn =>
    rw [abs_of_nonneg (le_of_not_gt hn)] at eq
    apply le_antisymm
    · apply (Int.le_ediv_iff_mul_le hy).mpr
      omega
    · apply Int.le_of_lt_add_one
      apply (Int.ediv_lt_iff_lt_mul hy).mpr
      rw [add_mul,one_mul]
      omega

end
end AGlob.Basin.Peak.Grid

/-! Bounds for the limb operations and digit expansion. The checked
intermediate magnitudes are strictly below the signed width limits. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

theorem mag_mul {a b u v : ℤ} (h : |a| ≤ u) (k : |b| ≤ v) : |a*b| ≤ u*v := by
  rw [abs_mul]
  exact mul_le_mul h k (abs_nonneg _) ((abs_nonneg _).trans h)

def moderate (x : ℤ) := -2^101 < x ∧ x < 2^101

theorem size {x : ℤ} (h : moderate x) : |x / limb| ≤ 2^61 ∧ |x % limb| < 2^40 := by
  obtain ⟨hl,hu⟩ := h
  have p : 0 < limb := by decide
  refine ⟨abs_le.mpr ⟨(Int.le_ediv_iff_mul_le p).mpr ?_,?_⟩,?_⟩
  · exact (show -(2^61)*limb = -(2^101:ℤ) by decide).le.trans hl.le
  · exact ((Int.ediv_lt_iff_lt_mul p).mpr (hu.trans_eq
      (show (2:ℤ)^101 = 2^61*limb by decide))).le
  · rw [abs_of_nonneg (Int.emod_nonneg _ p.ne')]
    exact Int.emod_lt_of_pos _ p

theorem shift_cap {x : ℤ} (h : |x| ≤ 2^80) : |x/limb| ≤ 2^40 := by
  obtain ⟨a,b⟩ := abs_le.mp h
  have p : 0 < limb := by decide
  refine abs_le.mpr ⟨(Int.le_ediv_iff_mul_le p).mpr ?_,?_⟩
  · exact le_trans (by decide : -(2^40)*limb ≤ -(2^80:ℤ)) a
  · apply Int.le_of_lt_add_one
    exact (Int.ediv_lt_iff_lt_mul p).mpr
      (lt_of_le_of_lt b (by decide : (2:ℤ)^80 < (2^40+1)*limb))

theorem product_widths {x y : ℤ} (hx : moderate x) (hy : moderate y) :
    let a := x/limb
    let b := y/limb
    let u := x%limb
    let v := y%limb
    |a*b| ≤ 2^122 ∧ |a*v| ≤ 2^101 ∧ |u*b| ≤ 2^101 ∧ |u*v| ≤ 2^80 ∧
    |a*v+u*b| ≤ 2^102 ∧ |a*v+u*b+u*v/limb| < 2^103 ∧ |down x y| ≤ 2^122 := by
  obtain ⟨a,u⟩ := size hx
  obtain ⟨b,v⟩ := size hy
  have ab := mag_mul a b
  have av := mag_mul a v.le
  have ub := mag_mul u.le b
  have uv := mag_mul u.le v.le
  have sh := shift_cap (show |x%limb*(y%limb)| ≤ 2^80 from uv)
  have st := abs_add_le (x/limb*(y%limb)) (x%limb*(y/limb))
  have ft := abs_add_le (x/limb*(y%limb)+x%limb*(y/limb)) (x%limb*(y%limb)/limb)
  refine ⟨ab,av,ub,uv,?_,?_,?_⟩
  · exact st.trans (add_le_add av ub)
  · exact lt_of_le_of_lt (ft.trans (add_le_add (st.trans (add_le_add av ub)) sh)) (by decide)
  · have x0 : |x| ≤ 2^101 := abs_le.mpr ⟨hx.1.le,hx.2.le⟩
    have y0 : |y| ≤ 2^101 := abs_le.mpr ⟨hy.1.le,hy.2.le⟩
    obtain ⟨l,r⟩ := abs_le.mp (mag_mul x0 y0)
    rw [down_eq]
    refine abs_le.mpr ⟨(Int.le_ediv_iff_mul_le scale_pos).mpr ?_,?_⟩
    · exact le_trans (by decide) l
    · apply Int.le_of_lt_add_one
      exact (Int.ediv_lt_iff_lt_mul scale_pos).mpr (lt_of_le_of_lt r (by decide))

def safeDigits (y : ℤ) : ℕ → ℤ → ℤ → Prop
  | 0,q,r => q < 2^120 ∧ 0 ≤ q ∧ 0 ≤ r ∧ r < y
  | n+1,q,r => q*radix < 2^120 ∧ r*radix < 2^121 ∧ 0 ≤ q ∧ 0 ≤ r ∧
      safeDigits y n (q*radix+r*radix/y) (r*radix%y)

theorem safe_digits {y : ℤ} (hy : 0 < y) (cap : y < 2^101) (n : ℕ) {q r : ℤ}
    (pq : 0 ≤ q) (size : (q+1)*radix^n ≤ 2^120) (pr : 0 ≤ r) (ry : r < y) :
    safeDigits y n q r := by
  induction n generalizing q r with
  | zero =>
    rw [pow_zero,mul_one] at size
    exact ⟨by omega,pq,pr,ry⟩
  | succ n ih =>
    rw [pow_succ',←mul_assoc] at size
    have pos := mul_nonneg pq radix_pos.le
    have top := (le_mul_of_one_le_right (mul_nonneg (add_nonneg pq zero_le_one) radix_pos.le)
      (one_le_pow₀ (show 1 ≤ radix by decide) (n:=n))).trans size
    have order : q*radix < (q+1)*radix := (mul_lt_mul_of_pos_right (by omega) radix_pos)
    have rr := mul_lt_mul_of_pos_right (ry.trans cap) radix_pos
    have low := mul_nonneg pr radix_pos.le
    refine ⟨order.trans_le top,rr,pq,pr,ih (add_nonneg pos (Int.ediv_nonneg low hy.le)) ?_
      (Int.emod_nonneg _ hy.ne') (Int.emod_lt_of_pos _ hy)⟩
    apply le_trans _ size
    apply mul_le_mul_of_nonneg_right _ (pow_nonneg radix_pos.le n)
    have m : r*radix/y < radix := (Int.ediv_lt_iff_lt_mul hy).mpr
      ((mul_lt_mul_of_pos_right ry radix_pos).trans_eq (mul_comm _ _))
    rw [add_mul,one_mul]
    omega

theorem quotient_widths {x y : ℤ} (hy : 0 < y) (h : moderate y) (b : |x|/y < 2^40) :
    safeDigits y 4 (|x|/y) (|x|%y) := by
  apply safe_digits hy h.2 _ (Int.ediv_nonneg (abs_nonneg _) hy.le) _ (Int.emod_nonneg _ hy.ne')
    (Int.emod_lt_of_pos _ hy)
  exact mul_le_mul_of_nonneg_right (show |x|/y+1 ≤ 2^40 by omega) (pow_nonneg radix_pos.le 4)

end
end AGlob.Basin.Peak.Grid

/-! Directed rounding interpreted as real inequalities. One mesh unit
covers every lower or upper rounding error, including for negative inputs. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

def mesh : ℝ := 1/(scale:ℝ)
def value (n : ℤ) := (n:ℝ)/(scale:ℝ)

theorem scale_real : 0 < (scale:ℝ) := by exact_mod_cast scale_pos
theorem mesh_pos : 0 < mesh := one_div_pos.mpr scale_real

@[simp] theorem value_zero : value 0 = 0 := by simp [value]
@[simp] theorem value_one : value 1 = mesh := by simp [value,mesh]
@[simp] theorem value_scale : value scale = 1 := div_self scale_real.ne'
@[simp] theorem value_neg (n : ℤ) : value (-n) = -value n := by simp [value,neg_div]
@[simp] theorem value_abs (n : ℤ) : value |n| = |value n| := by
  simp [value,abs_div,abs_of_pos scale_real]
@[simp] theorem value_add (m n : ℤ) : value (m+n) = value m+value n := by simp [value,add_div]
@[simp] theorem value_sub (m n : ℤ) : value (m-n) = value m-value n := by simp [value,sub_div]
@[simp] theorem value_le {m n : ℤ} : value m ≤ value n ↔ m ≤ n := by
  simp [value,div_le_div_iff_of_pos_right scale_real]
@[simp] theorem value_lt {m n : ℤ} : value m < value n ↔ m < n := by
  simp [value,div_lt_div_iff_of_pos_right scale_real]
@[simp] theorem value_pos {n : ℤ} : 0 < value n ↔ 0 < n :=
  by simpa only [value_zero] using (value_lt (m:=0) (n:=n))
@[simp] theorem value_nonneg {n : ℤ} : 0 ≤ value n ↔ 0 ≤ n :=
  by simpa only [value_zero] using (value_le (m:=0) (n:=n))

def Under (x : ℝ) (n : ℤ) := value n ≤ x ∧ x < value n + mesh
def Over (x : ℝ) (n : ℤ) := x ≤ value n ∧ value n < x + mesh

variable {x : ℝ} {n : ℤ}

theorem Under.err (h : Under x n) : |x - value n| ≤ mesh := by
  rw [abs_of_nonneg (sub_nonneg.mpr h.1)]
  linarith only [h.2]

theorem Over.err (h : Over x n) : |x - value n| ≤ mesh := by
  rw [abs_of_nonpos (sub_nonpos.mpr h.1)]
  linarith only [h.2]

theorem Under.upper (h : Under (-x) n) : Over x (-n) := by
  rw [Over,value_neg]
  constructor <;> linarith only [h.1,h.2]

theorem floor_bound (a : ℤ) {d : ℤ} (h : 0 < d) :
    Under ((a:ℝ)/(d:ℝ)/(scale:ℝ)) (a/d) := by
  have hp : 0 < (d:ℝ) := by exact_mod_cast h
  unfold Under value mesh
  rw [←add_div,div_le_div_iff_of_pos_right scale_real,div_lt_div_iff_of_pos_right scale_real,
    le_div_iff₀ hp,div_lt_iff₀ hp]
  exact ⟨by exact_mod_cast Int.ediv_mul_le a h.ne',by exact_mod_cast Int.lt_ediv_add_one_mul_self a h⟩

theorem down_bound (x y : ℤ) : Under (value x * value y) (down x y) := by
  rw [down_eq]
  have eq : value x * value y = ((x*y:ℤ):ℝ)/(scale:ℝ)/(scale:ℝ) := by
    rw [Int.cast_mul]
    unfold value
    ring
  rw [eq]
  exact floor_bound _ scale_pos

theorem up_bound (x y : ℤ) : Over (value x * value y) (up x y) :=
  Under.upper (by simpa only [value_neg,neg_mul] using down_bound (-x) y)

theorem smaller_bound (a : ℤ) {d : ℤ} (h : 0 < d) : Under (value a / (d:ℝ)) (smaller a d) := by
  rw [smaller_eq _ h,value,div_right_comm]
  exact floor_bound _ h

def larger (a d : ℤ) := -smaller (-a) d

theorem larger_bound (a : ℤ) {d : ℤ} (h : 0 < d) : Over (value a / (d:ℝ)) (larger a d) :=
  Under.upper (by simpa only [value_neg,neg_div] using smaller_bound (-a) h)

theorem quotient_bound (a : ℤ) {d : ℤ} (h : 0 < d) :
    Under (value a / value d) (quotient a d) := by
  rw [quotient_eq _ h]
  have eq : value a / value d = ((a*scale:ℤ):ℝ)/(d:ℝ)/(scale:ℝ) := by
    rw [Int.cast_mul]
    unfold value
    have sn := scale_real.ne'
    have dn : (d:ℝ) ≠ 0 := by exact_mod_cast h.ne'
    field_simp
  rw [eq]
  exact floor_bound _ h

def ratioUp (a d : ℤ) := -quotient (-a) d

theorem ratioUp_bound (a : ℤ) {d : ℤ} (h : 0 < d) : Over (value a / value d) (ratioUp a d) :=
  Under.upper (by simpa only [value_neg,neg_div] using quotient_bound (-a) h)

end
end AGlob.Basin.Peak.Grid

/-! Soundness of the complex discs used for the coefficient and slope
checks. The centers are real but the enclosed states can be complex. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

theorem prod_error {x y a b : ℂ} {r s A B : ℝ} (hx : ‖x-a‖ ≤ r) (hy : ‖y-b‖ ≤ s)
    (ha : ‖a‖ ≤ A) (hb : ‖b‖ ≤ B) :
    ‖x*y-a*b‖ ≤ r*(B+s)+A*s := by
  have cap := (norm_le_norm_sub_add y b).trans (add_le_add hy hb)
  rw [add_comm s B] at cap
  rw [show x*y-a*b = (x-a)*y+a*(y-b) by ring]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul,norm_mul]
  exact add_le_add (mul_le_mul hx cap (norm_nonneg _) ((norm_nonneg _).trans hx))
    (mul_le_mul ha hy (norm_nonneg _) ((norm_nonneg _).trans ha))

theorem complex_dist (a b : ℝ) : ‖(a:ℂ)-b‖ = |a-b| := by
  rw [←Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs]

theorem real_mag (a : ℝ) : ‖(a:ℂ)‖ = |a| := by rw [Complex.norm_real,Real.norm_eq_abs]

theorem triangle (x y z : ℂ) : ‖x-z‖ ≤ ‖x-y‖ + ‖y-z‖ := by
  simpa only [dist_eq_norm] using dist_triangle x y z

structure Disc where
  c : ℤ
  r : ℤ

namespace Disc
def center (a : Disc) : ℂ := value a.c
def cap (a : Disc) : ℤ := |a.c| + a.r
def Holds (a : Disc) (x : ℂ) := ‖x - a.center‖ ≤ value a.r
def add (a b : Disc) : Disc := ⟨a.c+b.c,a.r+b.r⟩
def neg (a : Disc) : Disc := ⟨-a.c,a.r⟩
def mul (a b : Disc) : Disc := ⟨down a.c b.c,1 + up a.r b.cap + up |a.c| b.r⟩
def divide (a : Disc) (d : ℤ) : Disc := ⟨smaller a.c d,larger a.r d+1⟩
def rational (n d : ℤ) : Disc :=
  let c := smaller (n*scale) d
  ⟨c,if c*d = n*scale then 0 else 1⟩
variable {a b : Disc} {x y : ℂ}

theorem norm_center (a : Disc) : ‖a.center‖ = value |a.c| := by rw [center,real_mag,value_abs]

theorem Holds.nonneg (h : a.Holds x) : 0 ≤ a.r :=
  value_nonneg.mp ((norm_nonneg _).trans h)

theorem Holds.upper (h : a.Holds x) : ‖x‖ ≤ value a.cap := by
  rw [cap,value_add,add_comm]
  exact (norm_le_norm_sub_add _ _).trans (add_le_add h (norm_center a).le)

theorem Holds.lower (h : a.Holds x) : value (|a.c|-a.r) ≤ ‖x‖ := by
  rw [value_sub,←norm_center,sub_le_iff_le_add,add_comm]
  have z := norm_le_norm_sub_add a.center x
  rw [norm_sub_rev] at z
  exact z.trans (add_le_add h le_rfl)

theorem Holds.plus (h : a.Holds x) (g : b.Holds y) : (a.add b).Holds (x+y) := by
  simp only [Holds,center,add,value_add,Complex.ofReal_add]
  rw [add_sub_add_comm]
  exact (norm_add_le _ _).trans (add_le_add h g)

theorem Holds.minus (h : a.Holds x) : a.neg.Holds (-x) := by
  simpa only [Holds,neg,center,value_neg,Complex.ofReal_neg,neg_sub_neg,norm_sub_rev] using h

theorem Holds.times (h : a.Holds x) (g : b.Holds y) : (a.mul b).Holds (x*y) := by
  have p := prod_error h g (norm_center a).le (norm_center b).le
  have u := (up_bound a.r b.cap).1
  rw [cap,value_add] at u
  have d : ‖a.center*b.center-(a.mul b).center‖ ≤ mesh := by
    rw [center,center,←Complex.ofReal_mul,center,complex_dist]
    exact (down_bound a.c b.c).err
  have q := (triangle (x*y) (a.center*b.center) (a.mul b).center).trans (add_le_add p d)
  simp only [Holds,mul,value_add,value_one]
  change ‖x*y-(a.mul b).center‖ ≤ _
  rw [cap]
  linarith only [q,u,(up_bound |a.c| b.r).1]

theorem Holds.divide (h : a.Holds x) {d : ℤ} (pos : 0 < d) :
    (a.divide d).Holds (x/(d:ℂ)) := by
  have dp : 0 < (d:ℝ) := by exact_mod_cast pos
  have hi : ‖x/(d:ℂ)-a.center/(d:ℂ)‖ ≤ value (larger a.r d) := by
    rw [←sub_div,norm_div,←Complex.ofReal_intCast,real_mag,abs_of_pos dp]
    exact (div_le_div_of_nonneg_right h dp.le).trans (larger_bound _ pos).1
  have lo : ‖a.center/(d:ℂ)-(a.divide d).center‖ ≤ mesh := by
    rw [center,←Complex.ofReal_intCast,←Complex.ofReal_div,center,complex_dist]
    exact (smaller_bound a.c pos).err
  refine (triangle _ (a.center/(d:ℂ)) _).trans ((add_le_add hi lo).trans_eq ?_)
  simp [Disc.divide]

theorem rational_correct (n : ℤ) {d : ℤ} (pos : 0 < d) :
    (rational n d).Holds ((n:ℂ)/(d:ℂ)) := by
  have fact : smaller (n*scale) d = quotient n d := by rw [smaller_eq _ pos,quotient_eq _ pos]
  have eq : value n / value d = (n:ℝ)/(d:ℝ) := div_div_div_cancel_right₀ scale_real.ne' _ _
  simp only [Holds,rational,center,fact]
  rw [←Complex.ofReal_intCast,←Complex.ofReal_intCast,←Complex.ofReal_div,complex_dist]
  split
  next exact_round =>
    have ex : (quotient n d:ℝ)*d = (n:ℝ)*scale := by exact_mod_cast exact_round
    have dn : (d:ℝ) ≠ 0 := by exact_mod_cast pos.ne'
    have cn : (scale:ℝ) ≠ 0 := scale_real.ne'
    have same : (n:ℝ)/d = value (quotient n d) := by
      unfold value
      field_simp
      linarith only [ex]
    rw [same,sub_self,abs_zero,value_zero]
  next =>
    rw [value_one,←eq]
    exact (quotient_bound n pos).err

end Disc

end
end AGlob.Basin.Peak.Grid

/-! Reciprocals on a separated disc and certification by a residual. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

theorem residual {x p : ℂ} {m R : ℝ} (pos : 0 < m) (lower : m ≤ ‖x‖)
    (defect : ‖1-p*x‖ ≤ R) : ‖x⁻¹-p‖ ≤ R/m := by
  have xn := norm_pos_iff.mp (pos.trans_le lower)
  have h : ‖x⁻¹-p‖ * ‖x‖ ≤ R := by
    rwa [←norm_mul,sub_mul,inv_mul_cancel₀ xn]
  exact (le_div_iff₀ pos).mpr ((mul_le_mul_of_nonneg_left lower (norm_nonneg _)).trans h)

namespace Disc
def inverseCenter (c : ℤ) := if 0 < c then quotient scale |c| else -quotient scale |c|
def reciprocal (a : Disc) : Disc :=
  ⟨inverseCenter a.c,1 + ratioUp (ratioUp a.r |a.c|) (|a.c|-a.r)⟩

theorem inverse_error {c : ℤ} (p : 0 < |c|) : |(value c)⁻¹-value (inverseCenter c)| ≤ mesh := by
  have q := (quotient_bound scale p).err
  rw [value_scale,one_div] at q
  unfold inverseCenter
  split
  next pos =>
    rwa [abs_of_pos pos] at q ⊢
  next neg =>
    rw [abs_of_nonpos (le_of_not_gt neg)] at q ⊢
    rw [value_neg,inv_neg] at q
    rw [value_neg,←abs_neg]
    rw [show -((value c)⁻¹ - -value (quotient scale (-c))) = -(value c)⁻¹ - value (quotient scale (-c)) by ring]
    exact q

variable {a : Disc} {x : ℂ}

theorem Holds.sep (h : a.Holds x) (p : a.r < |a.c|) : x ≠ 0 :=
  norm_pos_iff.mp ((value_pos.mpr (sub_pos.mpr p)).trans_le h.lower)

theorem Holds.exact_inverse (h : a.Holds x) (p : a.r < |a.c|) :
    ‖x⁻¹ - a.center⁻¹‖ ≤ value (ratioUp (ratioUp a.r |a.c|) (|a.c|-a.r)) := by
  have pos := h.nonneg.trans_lt p
  have cpos : 0 < ‖a.center‖ := (norm_center a).symm ▸ value_pos.mpr pos
  have m := sub_pos.mpr p
  have est : ‖1-a.center⁻¹*x‖ ≤ value (ratioUp a.r |a.c|) := by
    rw [show 1-a.center⁻¹*x = (a.center-x)/a.center by
      have nn := norm_pos_iff.mp cpos
      field_simp]
    rw [norm_div,norm_sub_rev,norm_center]
    exact (div_le_div_of_nonneg_right h (value_pos.mpr pos).le).trans (ratioUp_bound _ pos).1
  exact (residual (value_pos.mpr m) h.lower est).trans (ratioUp_bound _ m).1

theorem Holds.inv (h : a.Holds x) (p : a.r < |a.c|) : a.reciprocal.Holds x⁻¹ := by
  have r : ‖a.center⁻¹-a.reciprocal.center‖ ≤ mesh := by
    rw [center,←Complex.ofReal_inv,center,complex_dist]
    exact inverse_error (h.nonneg.trans_lt p)
  apply (triangle _ a.center⁻¹ _).trans
  exact (add_le_add (h.exact_inverse p) r).trans_eq (by simp [reciprocal,add_comm])

theorem Holds.div {b : Disc} {y : ℂ} (h : a.Holds x) (k : b.Holds y) (p : b.r < |b.c|) :
    (a.mul b.reciprocal).Holds (x/y) := by
  rw [div_eq_mul_inv]
  exact h.times (k.inv p)

end Disc

end
end AGlob.Basin.Peak.Grid

/-! Compression of the 70 signed coefficients before convolution.
The discarded mass is exact, with no change of sign in a retained term. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

abbrev Index := Fin 70
abbrev Terms := Index → ℤ
abbrev Weights := Index → ℂ

def mass (p : Terms) := ∑ i, |p i|
def slice (k : ℕ) (x : ℤ) := if x < 0 then -(|x|/2^k) else |x|/2^k
def packed (p : Terms) (k : ℕ) := fun i => slice k (p i)
def retained (p : Terms) (k : ℕ) := fun i => packed p k i * 2^k
def lost (p : Terms) (k : ℕ) := ∑ i, (|p i| - |retained p k i|)
def fits (p : Terms) (k : ℕ) := k ≤ 39 ∧ mass p / 2^k < 2^62

theorem mass_pos (p : Terms) : 0 ≤ mass p := Finset.sum_nonneg fun _ _ => abs_nonneg _

theorem fits_some {p : Terms} (small : mass p < 2^101) : fits p 39 :=
  ⟨le_rfl,(Int.ediv_lt_iff_lt_mul (by decide : (0:ℤ)<2^39)).mpr small⟩

theorem abs_slice (k : ℕ) (x : ℤ) : |slice k x| = |x|/2^k := by
  have pos := Int.ediv_nonneg (abs_nonneg x) (by positivity : 0 ≤ (2:ℤ)^k)
  unfold slice
  split
  · rw [abs_neg,abs_of_nonneg pos]
  · rw [abs_of_nonneg pos]

theorem retained_le (p : Terms) (k : ℕ) (i : Index) : |retained p k i| ≤ |p i| := by
  rw [retained,abs_mul,packed,abs_slice,abs_of_pos (by positivity : 0 < (2:ℤ)^k)]
  exact Int.ediv_mul_le _ (by positivity)

theorem retained_mass (p : Terms) (k : ℕ) : mass (retained p k) ≤ mass p :=
  Finset.sum_le_sum fun i _ => retained_le p k i

theorem packed_width {p : Terms} {k : ℕ} (h : fits p k) : mass (packed p k) < 2^62 := by
  apply lt_of_le_of_lt _ h.2
  rw [Int.le_ediv_iff_mul_le (by positivity : 0 < (2:ℤ)^k),mass,Finset.sum_mul]
  have e : ∑ i, |packed p k i| *2^k = mass (retained p k) := by
    simp only [mass,retained,abs_mul,abs_of_pos (by positivity : 0 < (2:ℤ)^k)]
  rw [e]
  exact retained_mass p k

theorem exact_loss (p : Terms) (k : ℕ) (i : Index) :
    |p i-retained p k i| = |p i| - |retained p k i| := by
  have cap := retained_le p k i
  have hp := Int.ediv_nonneg (abs_nonneg (p i)) (by positivity : 0 ≤ (2:ℤ)^k)
  have mv := mul_nonneg hp (by positivity : 0 ≤ (2:ℤ)^k)
  by_cases h : p i < 0
  · have s : retained p k i ≤ 0 := by
      rw [retained,packed,slice,if_pos h,neg_mul]
      exact neg_nonpos.mpr mv
    rw [abs_of_neg h,abs_of_nonpos s] at cap ⊢
    rw [abs_of_nonpos (by omega : p i - retained p k i ≤ 0)]
    omega
  · have s : 0 ≤ retained p k i := by
      rw [retained,packed,slice,if_neg h]
      exact mv
    rw [abs_of_nonneg (le_of_not_gt h),abs_of_nonneg s] at cap ⊢
    rw [abs_of_nonneg (sub_nonneg.mpr cap)]

theorem lost_eq (p : Terms) (k : ℕ) : lost p k = mass (p-retained p k) := by
  simp only [lost,mass,Pi.sub_apply,exact_loss]

theorem abs_sum_bound {p q : Terms} {k l : ℕ} (hp : fits p k) (hq : fits q l)
    (I : Finset (Index × Index)) :
    |∑ a ∈ I, packed p k a.1 * packed q l a.2| < 2^124 := by
  refine lt_of_le_of_lt (Finset.abs_sum_le_sum_abs _ _) ?_
  simp only [abs_mul]
  have u := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ I)
    (f:=fun a => |packed p k a.1| * |packed q l a.2|)
    (fun a _ _ => mul_nonneg (abs_nonneg _) (abs_nonneg _))
  apply lt_of_le_of_lt u
  rw [Fintype.sum_prod_type]
  simp only [←Finset.mul_sum,←Finset.sum_mul]
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_right (packed_width hp).le (mass_pos _))
    (mul_lt_mul_of_pos_left (packed_width hq) (by decide : (0:ℤ) < 2^62))

end
end AGlob.Basin.Peak.Grid

/-! Evaluation and packing estimates on a unit polydisc. Only a unit
modulus bound for each monomial is needed here. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

def eval (p : Terms) (w : Weights) := ∑ i, (value (p i):ℂ)*w i
def UnitWeights (w : Weights) := ∀ i, ‖w i‖ ≤ 1

variable {w : Weights}

theorem value_sum {ι : Type} (I : Finset ι) (f : ι → ℤ) :
    value (∑ i ∈ I, f i) = ∑ i ∈ I, value (f i) := by
  simp [value,div_eq_mul_inv,Finset.sum_mul]

theorem eval_add (p q : Terms) (w : Weights) : eval (p+q) w = eval p w + eval q w := by
  simp [eval,add_mul,Finset.sum_add_distrib]

theorem eval_sub (p q : Terms) (w : Weights) : eval (p-q) w = eval p w - eval q w := by
  simp [eval,sub_mul,Finset.sum_sub_distrib]

theorem eval_norm (p : Terms) (hw : UnitWeights w) : ‖eval p w‖ ≤ value (mass p) := by
  rw [eval,mass,value_sum]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [norm_mul,real_mag,value_abs]
  exact mul_le_of_le_one_right (abs_nonneg _) (hw i)

theorem packing (p : Terms) (k : ℕ) (hw : UnitWeights w) :
    ‖eval p w - eval (retained p k) w‖ ≤ value (lost p k) := by
  rw [←eval_sub,lost_eq]
  exact eval_norm _ hw

theorem pack_error (p q : Terms) (k l : ℕ) (hw : UnitWeights w) :
    ‖eval p w*eval q w-eval (retained p k) w*eval (retained q l) w‖ ≤
      value (up (lost p k) (mass q))+value (up (mass p) (lost q l)) := by
  have a := (eval_norm (retained p k) hw).trans (value_le.mpr (retained_mass p k))
  have b := eval_norm q hw
  have e := packing p k hw
  have f := packing q l hw
  rw [show eval p w*eval q w-eval (retained p k) w*eval (retained q l) w =
      (eval p w-eval (retained p k) w)*eval q w +
        eval (retained p k) w*(eval q w-eval (retained q l) w) by ring]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul,norm_mul]
  exact add_le_add ((mul_le_mul e b (norm_nonneg _) ((norm_nonneg _).trans e)).trans
      (up_bound _ _).1) ((mul_le_mul a f (norm_nonneg _) ((norm_nonneg _).trans a)).trans
      (up_bound _ _).1)

def linearForm (a : Index → ℝ) (w : Weights) := ∑ i, (a i:ℂ)*w i

theorem value_count : value 70 = 70*mesh := by
  unfold value mesh
  push_cast
  ring

theorem round_eval {p : Terms} {a : Index → ℝ} (hw : UnitWeights w)
    (h : ∀ i, |a i - value (p i)| ≤ mesh) : ‖linearForm a w - eval p w‖ ≤ value 70 := by
  rw [linearForm,eval,←Finset.sum_sub_distrib,value_count]
  apply (norm_sum_le _ _).trans
  have e : (70:ℝ)*mesh = ∑ _i : Index, mesh := by simp [Index]
  rw [e]
  apply Finset.sum_le_sum
  intro i _
  rw [←sub_mul,norm_mul,complex_dist]
  exact (mul_le_of_le_one_right (abs_nonneg _) (hw i)).trans (h i)

structure Model where
  a : Terms
  r : ℤ

namespace Model
def Holds (p : Model) (w : Weights) (z : ℂ) := ‖z-eval p.a w‖ ≤ value p.r
def add (p q : Model) : Model := ⟨p.a+q.a,p.r+q.r⟩
def sub (p q : Model) : Model := ⟨p.a-q.a,p.r+q.r⟩
def polynomial (p : Model) : Model := ⟨p.a,0⟩

variable {p q : Model} {x y : ℂ}

theorem Holds.plus (h : p.Holds w x) (g : q.Holds w y) : (p.add q).Holds w (x+y) := by
  simp only [Holds,add,eval_add,value_add,add_sub_add_comm]
  exact (norm_add_le _ _).trans (add_le_add h g)

theorem Holds.minus (h : p.Holds w x) (g : q.Holds w y) : (p.sub q).Holds w (x-y) := by
  simp only [Holds,sub,eval_sub,value_add]
  rw [sub_sub_sub_comm]
  exact (norm_sub_le _ _).trans (add_le_add h g)

theorem polynomial_holds (p : Model) (w : Weights) : p.polynomial.Holds w (eval p.a w) := by
  simp [Holds,polynomial]

end Model

end
end AGlob.Basin.Peak.Grid

/-! Tail of the product. Regroup all discarded pairs by the first degree,
using the sums of absolute coefficients before packing. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

abbrev Order := Index → ℕ
def High (d : Order) (x y : Index → ℝ) :=
  ∑ i, ∑ j, if 4 < d i+d j then x i*y j else 0
def level (d : Order) (p : Terms) (k : ℕ) := ∑ i, if d i = k then |p i| else 0
def remaining (d : Order) (q : Terms) (k : ℕ) := ∑ j, if 4 < k+d j then |q j| else 0
def highCost (d : Order) (p q : Terms) :=
  ∑ k ∈ Finset.Icc 1 4, up (level d p k) (remaining d q k)
def clipped (d : Order) (p q : Terms) (w : Weights) :=
  ∑ i, ∑ j, if d i+d j ≤ 4 then (value (p i):ℂ)*w i*((value (q j):ℂ)*w j) else 0

variable {d : Order}

theorem group_high (hd : ∀ i, d i ≤ 4) (x y : Index → ℝ) :
    High d x y = ∑ k ∈ Finset.Icc 1 4, (∑ i, if d i=k then x i else 0) *
      (∑ j, if 4 < k+d j then y j else 0) := by
  simp only [High,Finset.sum_mul,ite_mul,zero_mul]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  by_cases z : d i = 0
  · have eq : ∀ j, ¬4 < d i + d j := fun j => by simpa [z] using hd j
    simp only [if_neg (eq _),Finset.sum_const_zero]
    symm
    apply Finset.sum_eq_zero
    intro k hk
    exact if_neg (by have := (Finset.mem_Icc.mp hk).1; omega)
  · have inc : d i ∈ Finset.Icc 1 4 := Finset.mem_Icc.mpr ⟨by omega,hd _⟩
    rw [Finset.sum_eq_single_of_mem (d i) inc]
    · simp [Finset.mul_sum,mul_ite]
    · intro k _ h
      exact if_neg (Ne.symm h)

theorem high_charge (hd : ∀ i, d i ≤ 4) (p q : Terms) :
    High d (fun i => value |p i|) (fun j => value |q j|) ≤ value (highCost d p q) := by
  rw [group_high hd,highCost,value_sum]
  apply Finset.sum_le_sum
  intro k _
  have bound := (up_bound (level d p k) (remaining d q k)).1
  simpa only [level,remaining,value_sum,apply_ite value,value_zero] using bound

theorem clip_error {w : Weights} (hw : UnitWeights w) (hd : ∀ i, d i ≤ 4)
    (p q : Terms) (k l : ℕ) :
    ‖eval (retained p k) w*eval (retained q l) w -
        clipped d (retained p k) (retained q l) w‖ ≤ value (highCost d p q) := by
  apply le_trans _ (high_charge hd p q)
  rw [eval,eval,Finset.sum_mul,clipped,←Finset.sum_sub_distrib]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [Finset.mul_sum,←Finset.sum_sub_distrib]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  by_cases a : d i+d j ≤ 4
  · rw [if_pos a,sub_self,norm_zero,if_neg (not_lt.mpr a)]
  · rw [if_neg a,sub_zero,if_pos (lt_of_not_ge a),norm_mul]
    have cap (u : Terms) (m : ℕ) (n : Index) :
        ‖(value (retained u m n):ℂ)*w n‖ ≤ value |u n| := by
      rw [norm_mul,real_mag,←value_abs]
      exact (mul_le_of_le_one_right (value_nonneg.mpr (abs_nonneg _)) (hw n)).trans
        (value_le.mpr (retained_le u m n))
    exact mul_le_mul (cap p k i) (cap q l j) (norm_nonneg _) (value_nonneg.mpr (abs_nonneg _))

end
end AGlob.Basin.Peak.Grid

/-! Reindexing the retained products by their output monomial.
The convolution rounds once for each output index. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

abbrev Join := Index → Index → Index
def Compatible (d : Order) (J : Join) (w : Weights) :=
  ∀ i j, d i+d j ≤ 4 → w i*w j = w (J i j)
def bin (d : Order) (J : Join) (p q : Terms) (u : Index) : ℤ :=
  ∑ i, ∑ j, if d i+d j ≤ 4 ∧ J i j = u then p i*q j else 0
def scaled (s : ℕ) (n : ℤ) := (n:ℝ)/(2:ℝ)^s/(scale:ℝ)
def conv (d : Order) (J : Join) (p q : Terms) (k l : ℕ) : Terms :=
  fun i => bin d J (packed p k) (packed q l) i / 2^(80-k-l)

theorem scaled_sum {ι : Type} (s : ℕ) (I : Finset ι) (f : ι → ℤ) :
    scaled s (∑ i ∈ I, f i) = ∑ i ∈ I, scaled s (f i) := by
  simp [scaled,div_eq_mul_inv,Finset.sum_mul]

theorem scaled_mul {k l : ℕ} (size : k+l ≤ 80) (p q : Terms) (i j : Index) :
    scaled (80-k-l) (packed p k i * packed q l j) =
      value (retained p k i) * value (retained q l j) := by
  have pow : (scale:ℝ) = 2^k*2^l*2^(80-k-l) := by
    rw [←pow_add,←pow_add,show k+l+(80-k-l) = 80 by omega]
    simp only [scale,Int.cast_pow,Int.cast_ofNat]
  simp only [scaled,value,retained,Int.cast_mul,Int.cast_pow,Int.cast_ofNat,pow]
  field_simp

theorem distribute {ι τ σ : Type} [Fintype ι] [Fintype τ] [Fintype σ]
    (f : ι → τ → σ → ℂ) :
    (∑ i, ∑ j, ∑ l, f i j l) = ∑ j, ∑ l, ∑ i, f i j l := by
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_comm

variable {d : Order} {J : Join} {w : Weights} {p q : Terms} {k l : ℕ}

theorem grouped (hw : Compatible d J w) (hp : fits p k) (hq : fits q l) :
    linearForm (fun u => scaled (80-k-l) (bin d J (packed p k) (packed q l) u)) w =
      clipped d (retained p k) (retained q l) w := by
  simp only [linearForm,bin,scaled_sum,Complex.ofReal_sum,Finset.sum_mul]
  rw [distribute]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  have small : k+l ≤ 80 := by have := hp.1; have := hq.1; omega
  by_cases a : d i + d j ≤ 4
  · rw [Finset.sum_eq_single (J i j),if_pos a,if_pos (And.intro a rfl),
      scaled_mul small,Complex.ofReal_mul,←hw i j a]
    · ring
    · intro u _ ne
      simp [Ne.symm ne,scaled]
    · simp
  · simp [a,scaled]

theorem convolution_error (hw : UnitWeights w) (comp : Compatible d J w)
    (hp : fits p k) (hq : fits q l) :
    ‖clipped d (retained p k) (retained q l) w - eval (conv d J p q k l) w‖ ≤ value 70 := by
  rw [←grouped comp hp hq]
  apply round_eval hw
  intro i
  have bound := (floor_bound (bin d J (packed p k) (packed q l) i)
    (by positivity : 0 < (2:ℤ)^(80-k-l))).err
  simpa only [conv,scaled,Int.cast_pow,Int.cast_ofNat] using bound

theorem bin_width (d : Order) (J : Join) (hp : fits p k) (hq : fits q l) (u : Index) :
    |bin d J (packed p k) (packed q l) u| < 2^124 := by
  have b := abs_sum_bound hp hq (Finset.univ.filter (fun a => d a.1+d a.2 ≤ 4 ∧ J a.1 a.2=u))
  rw [Finset.sum_filter,Fintype.sum_prod_type] at b
  exact b

end
end AGlob.Basin.Peak.Grid

/-! Soundness of the complete product, using exactly the five additional
charges and the high-order sums of accumulate in grid.hpp. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

namespace Model
def product (d : Order) (J : Join) (p q : Model) (k l : ℕ) : Model :=
  ⟨conv d J p.a q.a k l,70 + up p.r (mass q.a+q.r) + up (mass p.a) q.r +
    up (lost p.a k) (mass q.a) + up (mass p.a) (lost q.a l) + highCost d p.a q.a⟩

def enclosure (p : Model) : Disc := ⟨p.a 0,p.r+∑ i ∈ Finset.univ.erase 0, |p.a i|⟩
variable {p q : Model} {w : Weights} {d : Order} {J : Join} {k l : ℕ} {x y : ℂ}

theorem Holds.times (h : p.Holds w x) (g : q.Holds w y) (hw : UnitWeights w)
    (hd : ∀ i, d i ≤ 4) (comp : Compatible d J w) (hp : fits p.a k) (hq : fits q.a l) :
    (product d J p q k l).Holds w (x*y) := by
  let a := eval p.a w*eval q.a w
  let b := eval (retained p.a k) w*eval (retained q.a l) w
  let c := clipped d (retained p.a k) (retained q.a l) w
  let f := eval (conv d J p.a q.a k l) w
  have u := prod_error h g (eval_norm p.a hw) (eval_norm q.a hw)
  have v := (up_bound p.r (mass q.a+q.r)).1
  rw [value_add] at v
  have u1 := u.trans (add_le_add v (up_bound _ _).1)
  have u2 := (triangle (x*y) a b).trans (add_le_add u1 (pack_error p.a q.a k l hw))
  have u3 := (triangle (x*y) b c).trans (add_le_add u2 (clip_error hw hd p.a q.a k l))
  have u4 := (triangle (x*y) c f).trans (add_le_add u3 (convolution_error hw comp hp hq))
  simp only [Holds,product,value_add]
  exact u4.trans_eq (by ring)

theorem Holds.disc (h : p.Holds w x) (hw : UnitWeights w) (base : w 0 = 1) :
    p.enclosure.Holds x := by
  apply (triangle _ (eval p.a w) _).trans
  simp only [enclosure,value_add]
  apply add_le_add h
  have e : eval p.a w = ∑ i ∈ Finset.univ.erase (0:Index), (value (p.a i):ℂ)*w i +
      (value (p.a 0):ℂ) := by
    have t := Finset.sum_erase_add _ (fun i => (value (p.a i):ℂ)*w i)
      (Finset.mem_univ (0:Index))
    simpa only [eval,base,mul_one] using t.symm
  rw [e,Disc.center,add_sub_cancel_right,value_sum]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [norm_mul,real_mag,value_abs]
  exact mul_le_of_le_one_right (abs_nonneg _) (hw i)

theorem cap_eq (p : Model) : p.enclosure.cap = mass p.a + p.r := by
  have h := Finset.sum_erase_add _ (fun i => |p.a i|) (Finset.mem_univ (0:Index))
  simp only [Disc.cap,enclosure,mass]
  rw [←h]
  ring

def inverse (p : Model) (proposed : Terms) (res : Model) : Model :=
  ⟨proposed,ratioUp res.enclosure.cap (|p.enclosure.c|-p.enclosure.r)⟩

theorem Holds.inv (h : p.Holds w x) (hw : UnitWeights w) (base : w 0 = 1)
    (pos : p.enclosure.r < |p.enclosure.c|) (q : Terms) (res : Model)
    (hr : res.Holds w (1-eval q w*x)) : x ≠ 0 ∧ (inverse p q res).Holds w x⁻¹ := by
  have u := h.disc hw base
  have m := sub_pos.mpr pos
  exact ⟨u.sep pos,(residual (value_pos.mpr m) u.lower (hr.disc hw base).upper).trans
    (ratioUp_bound _ m).1⟩

end Model

end
end AGlob.Basin.Peak.Grid

/-! Constant discs, multiplication by a disc and division by a positive
integer. All 70 coefficient roundings are included. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

namespace Model
def scalar (a : Disc) (p : Model) : Model :=
  ⟨fun i => down a.c (p.a i),up |a.c| p.r + up a.r p.enclosure.cap + 70⟩
def divide (p : Model) (d : ℤ) : Model :=
  ⟨fun i => smaller (p.a i) d,larger p.r d+70⟩
def const (a : Disc) : Model := ⟨fun i => if i = 0 then a.c else 0,a.r⟩

variable {p : Model} {w : Weights} {x y : ℂ} {a : Disc}

theorem const_holds (h : a.Holds x) (base : w 0 = 1) : (const a).Holds w x := by
  have eq : eval (const a).a w = a.center := by
    rw [eval,Finset.sum_eq_single (0:Index)]
    · simp [const,base,Disc.center]
    · intro i _ ne
      simp [const,ne]
    · simp
  rw [Holds,eq]
  exact h

theorem Holds.scalar (h : p.Holds w y) (g : a.Holds x) (hw : UnitWeights w) :
    (Model.scalar a p).Holds w (x*y) := by
  have z := prod_error g h (a.norm_center).le (eval_norm p.a hw)
  have f := (up_bound a.r p.enclosure.cap).1
  rw [cap_eq,value_add] at f
  have v := z.trans (add_le_add f (up_bound _ _).1)
  have r := round_eval (p:=(Model.scalar a p).a) (a:=fun i => value a.c*value (p.a i)) hw
    (fun i => (down_bound a.c (p.a i)).err)
  have eq : linearForm (fun i => value a.c * value (p.a i)) w = a.center*eval p.a w := by
    simp [linearForm,Disc.center,eval,Finset.mul_sum,mul_assoc]
  rw [eq] at r
  exact ((triangle _ _ _).trans (add_le_add v r)).trans_eq (by simp only [Model.scalar,value_add,cap_eq];ring)

theorem Holds.divide (h : p.Holds w x) (hw : UnitWeights w) {d : ℤ} (pos : 0 < d) :
    (p.divide d).Holds w (x/(d:ℂ)) := by
  have dp : 0 < (d:ℝ) := by exact_mod_cast pos
  have hi : ‖x/(d:ℂ)-eval p.a w/(d:ℂ)‖ ≤ value (larger p.r d) := by
    rw [←sub_div,norm_div,←Complex.ofReal_intCast,real_mag,abs_of_pos dp]
    exact (div_le_div_of_nonneg_right h dp.le).trans (larger_bound _ pos).1
  have r := round_eval (p:=(p.divide d).a) (a:=fun i => value (p.a i)/(d:ℝ)) hw
    (fun i => (smaller_bound (p.a i) pos).err)
  have eq : linearForm (fun i => value (p.a i)/(d:ℝ)) w = eval p.a w/(d:ℂ) := by
    simp only [linearForm,eval,Complex.ofReal_div,Complex.ofReal_intCast]
    simp only [div_eq_mul_inv,Finset.sum_mul]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [eq] at r
  exact ((triangle _ _ _).trans (add_le_add hi r)).trans_eq (by simp [Model.divide])

end Model

end
end AGlob.Basin.Peak.Grid

/-! The concrete 70-exponent basis. Rank counts earlier degrees and
then earlier exponents in descending lexicographic order. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

abbrev Power := ℕ × ℕ × ℕ × ℕ

def exponents : Array Power :=
  #[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),
    (2,0,0,0),(1,1,0,0),(1,0,1,0),(1,0,0,1),(0,2,0,0),
    (0,1,1,0),(0,1,0,1),(0,0,2,0),(0,0,1,1),(0,0,0,2),
    (3,0,0,0),(2,1,0,0),(2,0,1,0),(2,0,0,1),(1,2,0,0),
    (1,1,1,0),(1,1,0,1),(1,0,2,0),(1,0,1,1),(1,0,0,2),
    (0,3,0,0),(0,2,1,0),(0,2,0,1),(0,1,2,0),(0,1,1,1),
    (0,1,0,2),(0,0,3,0),(0,0,2,1),(0,0,1,2),(0,0,0,3),
    (4,0,0,0),(3,1,0,0),(3,0,1,0),(3,0,0,1),(2,2,0,0),
    (2,1,1,0),(2,1,0,1),(2,0,2,0),(2,0,1,1),(2,0,0,2),
    (1,3,0,0),(1,2,1,0),(1,2,0,1),(1,1,2,0),(1,1,1,1),
    (1,1,0,2),(1,0,3,0),(1,0,2,1),(1,0,1,2),(1,0,0,3),
    (0,4,0,0),(0,3,1,0),(0,3,0,1),(0,2,2,0),(0,2,1,1),
    (0,2,0,2),(0,1,3,0),(0,1,2,1),(0,1,1,2),(0,1,0,3),
    (0,0,4,0),(0,0,3,1),(0,0,2,2),(0,0,1,3),(0,0,0,4)]

def E (i : Index) : Power := exponents[i.val]'(show i.val < 70 from i.isLt)
def order (e : Power) := e.1+e.2.1+e.2.2.1+e.2.2.2
def degree (i : Index) := order (E i)
def rank (e : Power) : ℕ :=
  let n := order e
  let m := e.2.1+e.2.2.1+e.2.2.2
  let l := e.2.2.1+e.2.2.2
  n*(n+1)*(n+2)*(n+3)/24 + m*(m+1)*(m+2)/6 + l*(l+1)/2 + e.2.2.2

def join (i j : Index) : Index := ⟨rank (E i+E j)%70,Nat.mod_lt _ (by decide)⟩

set_option maxHeartbeats 6000000 in
theorem order_check : ∀ i : Index, degree i ≤ 4 ∧ rank (E i) = i.val := by decide +kernel

theorem degree_le (i : Index) : degree i ≤ 4 := (order_check i).1

theorem unique_index : Function.Injective E := by
  intro i j h
  exact Fin.ext ((order_check i).2.symm.trans ((congrArg rank h).trans (order_check j).2))

set_option maxHeartbeats 10000000 in
theorem join_check : ∀ i j : Index, degree i+degree j ≤ 4 → E (join i j) = E i+E j := by
  decide +kernel

def monomial (x : Fin 4 → ℂ) (e : Power) :=
  x 0^e.1 * x 1^e.2.1 * x 2^e.2.2.1 * x 3^e.2.2.2

def weights (x : Fin 4 → ℂ) (i : Index) := monomial x (E i)

theorem base_weight (x : Fin 4 → ℂ) : weights x 0 = 1 := by
  rw [weights,show E 0 = (0,0,0,0) from rfl]
  simp [monomial]

theorem basis_prod (x : Fin 4 → ℂ) : Compatible degree join (weights x) := by
  intro i j h
  simp only [weights,join_check _ _ h,monomial,Prod.fst_add,Prod.snd_add,pow_add]
  ring

theorem basis_unit {x : Fin 4 → ℂ} (hx : ∀ j, ‖x j‖ ≤ 1) : UnitWeights (weights x) := by
  intro i
  have aux (j : Fin 4) (m : ℕ) : ‖x j‖^m ≤ 1 :=
    pow_le_one₀ (norm_nonneg _) (hx j)
  simp only [weights,monomial,norm_mul,norm_pow]
  exact mul_le_one₀ (mul_le_one₀ (mul_le_one₀ (aux _ _) (by positivity) (aux _ _))
    (by positivity) (aux _ _)) (by positivity) (aux _ _)

end
end AGlob.Basin.Peak.Grid

/-! The grid results specialized to the actual degree-four basis. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

def kept : List (Index × Index) :=
  (List.finRange 70).flatMap fun i =>
    ((List.finRange 70).filter fun j => degree i+degree j ≤ 4).map fun j => (i,j)

set_option maxHeartbeats 14000000 in
theorem kept_count : kept.length = 495 := by decide +kernel

theorem mem_kept (i j : Index) : (i,j) ∈ kept ↔ degree i+degree j ≤ 4 := by
  simp [kept]

set_option maxHeartbeats 10000000 in
theorem sorted : ∀ i j : Index, i ≤ j → degree i ≤ degree j := by decide +kernel

theorem remaining_levels (q : Terms) (k : ℕ) :
    remaining degree q k = ∑ n ∈ Finset.Icc (5-k) 4, level degree q n := by
  unfold remaining level
  rw [Finset.sum_comm (s:=Finset.Icc (5-k) 4)]
  apply Finset.sum_congr rfl
  intro i _
  have bound := degree_le i
  by_cases a : 4 < k+degree i
  · have m : degree i ∈ Finset.Icc (5-k) 4 := Finset.mem_Icc.mpr ⟨by omega,bound⟩
    rw [if_pos a,Finset.sum_eq_single_of_mem (degree i) m,if_pos rfl]
    intro n _ ne
    exact if_neg (Ne.symm ne)
  · rw [if_neg a]
    symm
    apply Finset.sum_eq_zero
    intro n hn
    obtain ⟨l,_⟩ := Finset.mem_Icc.mp hn
    exact if_neg (by omega)

def Encloses (p : Model) (z : Fin 4 → ℂ) (x : ℂ) := p.Holds (weights z) x
def mul (p q : Model) (k l : ℕ) := Model.product degree join p q k l

variable {p q : Model} {z : Fin 4 → ℂ} {x y : ℂ} {k l : ℕ}

theorem checked_product (hz : ∀ j, ‖z j‖ ≤ 1) (h : Encloses p z x) (g : Encloses q z y)
    (hp : fits p.a k) (hq : fits q.a l) : Encloses (mul p q k l) z (x*y) :=
  Model.Holds.times h g (basis_unit hz) degree_le (basis_prod z) hp hq

theorem checked_accumulation {s : Model} {v : ℂ} (hz : ∀ j, ‖z j‖ ≤ 1)
    (hs : Encloses s z v) (h : Encloses p z x) (g : Encloses q z y)
    (hp : fits p.a k) (hq : fits q.a l) :
    Encloses (s.add (mul p q k l)) z (v+x*y) :=
  Model.Holds.plus hs (checked_product hz h g hp hq)

def one := Model.const ⟨scale,0⟩

theorem one_encloses (z : Fin 4 → ℂ) : Encloses one z 1 :=
  Model.const_holds (by simp [Disc.Holds,Disc.center]) (base_weight z)

def invert (p : Model) (a : Terms) (k l : ℕ) :=
  Model.inverse p a (one.sub (mul ⟨a,0⟩ p k l))

theorem checked_inverse (hz : ∀ j, ‖z j‖ ≤ 1) (h : Encloses p z x)
    (pos : p.enclosure.r < |p.enclosure.c|) (a : Terms)
    (ha : fits a k) (hp : fits p.a l) : x ≠ 0 ∧ Encloses (invert p a k l) z x⁻¹ := by
  have candidate : Encloses ⟨a,0⟩ z (eval a (weights z)) := by
    simp [Encloses,Model.Holds]
  have r := Model.Holds.minus (one_encloses z) (checked_product hz candidate h ha hp)
  exact Model.Holds.inv h (basis_unit hz) (base_weight z) pos a _ r

end
end AGlob.Basin.Peak.Grid

#print axioms AGlob.Basin.Peak.Grid.split_product
#print axioms AGlob.Basin.Peak.Grid.down_eq
#print axioms AGlob.Basin.Peak.Grid.up_eq
#print axioms AGlob.Basin.Peak.Grid.smaller_eq
#print axioms AGlob.Basin.Peak.Grid.digit_spec
#print axioms AGlob.Basin.Peak.Grid.quotient_eq
#print axioms AGlob.Basin.Peak.Grid.size
#print axioms AGlob.Basin.Peak.Grid.product_widths
#print axioms AGlob.Basin.Peak.Grid.quotient_widths
#print axioms AGlob.Basin.Peak.Grid.floor_bound
#print axioms AGlob.Basin.Peak.Grid.down_bound
#print axioms AGlob.Basin.Peak.Grid.up_bound
#print axioms AGlob.Basin.Peak.Grid.smaller_bound
#print axioms AGlob.Basin.Peak.Grid.larger_bound
#print axioms AGlob.Basin.Peak.Grid.quotient_bound
#print axioms AGlob.Basin.Peak.Grid.ratioUp_bound
#print axioms AGlob.Basin.Peak.Grid.Disc.Holds.times
#print axioms AGlob.Basin.Peak.Grid.Disc.Holds.divide
#print axioms AGlob.Basin.Peak.Grid.Disc.rational_correct
#print axioms AGlob.Basin.Peak.Grid.residual
#print axioms AGlob.Basin.Peak.Grid.Disc.Holds.inv
#print axioms AGlob.Basin.Peak.Grid.Disc.Holds.div
#print axioms AGlob.Basin.Peak.Grid.fits_some
#print axioms AGlob.Basin.Peak.Grid.packed_width
#print axioms AGlob.Basin.Peak.Grid.lost_eq
#print axioms AGlob.Basin.Peak.Grid.abs_sum_bound
#print axioms AGlob.Basin.Peak.Grid.eval_norm
#print axioms AGlob.Basin.Peak.Grid.pack_error
#print axioms AGlob.Basin.Peak.Grid.round_eval
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.plus
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.minus
#print axioms AGlob.Basin.Peak.Grid.group_high
#print axioms AGlob.Basin.Peak.Grid.high_charge
#print axioms AGlob.Basin.Peak.Grid.clip_error
#print axioms AGlob.Basin.Peak.Grid.scaled_mul
#print axioms AGlob.Basin.Peak.Grid.grouped
#print axioms AGlob.Basin.Peak.Grid.convolution_error
#print axioms AGlob.Basin.Peak.Grid.bin_width
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.times
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.disc
#print axioms AGlob.Basin.Peak.Grid.Model.cap_eq
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.inv
#print axioms AGlob.Basin.Peak.Grid.Model.const_holds
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.scalar
#print axioms AGlob.Basin.Peak.Grid.Model.Holds.divide
#print axioms AGlob.Basin.Peak.Grid.order_check
#print axioms AGlob.Basin.Peak.Grid.unique_index
#print axioms AGlob.Basin.Peak.Grid.join_check
#print axioms AGlob.Basin.Peak.Grid.basis_prod
#print axioms AGlob.Basin.Peak.Grid.basis_unit
#print axioms AGlob.Basin.Peak.Grid.kept_count
#print axioms AGlob.Basin.Peak.Grid.mem_kept
#print axioms AGlob.Basin.Peak.Grid.sorted
#print axioms AGlob.Basin.Peak.Grid.remaining_levels
#print axioms AGlob.Basin.Peak.Grid.checked_product
#print axioms AGlob.Basin.Peak.Grid.checked_accumulation
#print axioms AGlob.Basin.Peak.Grid.checked_inverse
```

### File `AASLines`

```lean
/-
Weighted Cauchy and image tests for the four-variable Taylor models.
By @0thomas with Codex (GPT-6). Companion to desk #17917.
This module checks the normalized speed, derivative budget, offset intervals,
amplitude increment and rational graph regularity. It imports AASGrid.
-/
import AASGrid
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.DiffContOnCl

set_option format.width 180

/-! A function value and its directional derivative. No lower bound on
the function is needed to combine these estimates. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

structure Estimate (f : ℂ → ℂ) (a : ℂ) (r m : ℝ) : Prop where
  regular : Differentiable ℂ f
  size : ‖f a‖ ≤ r
  slope : ‖deriv f a‖ ≤ r*m

namespace Estimate
variable {f g : ℂ → ℂ} {a : ℂ} {r s u v : ℝ}

theorem const (a z : ℂ) : Estimate (fun _ => z) a ‖z‖ 0 := by
  exact ⟨differentiable_const _,le_rfl,by simp⟩

theorem mul (p : Estimate f a r u) (q : Estimate g a s v) :
    Estimate (fun z => f z*g z) a (r*s) (u+v) := by
  have rp := (norm_nonneg _).trans p.size
  have sp := (norm_nonneg _).trans q.size
  have up := (norm_nonneg _).trans p.slope
  refine ⟨p.regular.fun_mul q.regular,?_,?_⟩
  · rw [norm_mul]
    exact mul_le_mul p.size q.size (norm_nonneg _) rp
  · rw [((p.regular a).hasDerivAt.fun_mul (q.regular a).hasDerivAt).deriv]
    apply (norm_add_le _ _).trans
    rw [norm_mul,norm_mul]
    exact (add_le_add (mul_le_mul p.slope q.size (norm_nonneg _) up)
      (mul_le_mul p.size q.slope (norm_nonneg _) rp)).trans_eq (by ring)

theorem pow (p : Estimate f a r u) (n : ℕ) :
    Estimate (fun z => f z ^ n) a (r^n) (n*u) := by
  induction n with
  | zero => simpa using const a 1
  | succ n ih =>
    simpa only [pow_succ,Nat.cast_succ,add_mul,one_mul] using ih.mul p

end Estimate

def affine (a x v z : ℂ) := x + (z-a)*v

theorem affine_estimate {x v : ℂ} {r m : ℝ} (a : ℂ) (hx : ‖x‖ ≤ r) (hv : ‖v‖ ≤ r*m) :
    Estimate (affine a x v) a r m := by
  have e : HasDerivAt (affine a x v) v a := by
    exact ((((hasDerivAt_id' a).sub_const a).mul_const v).const_add x).congr_deriv (one_mul v)
  exact ⟨by unfold affine;fun_prop,by simpa [affine] using hx,by rwa [e.deriv]⟩

end
end AGlob.Basin.Peak.Grid

/-! A weighted chord inside a contracting box. The parameter is fixed.
The real half-widths are two thirds of the complex model radii. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

open Metric
abbrev Input := Fin 4 → ℂ

structure Line (a : ℂ) where
  x : Input
  v : Input
  u : Fin 4 → ℝ
  M : ℝ
  pos : 0 < M
  first : ‖x 0‖ ≤ 1
  frozen : v 0 = 0
  small : ∀ i, i ≠ 0 → ‖x i‖ ≤ 2/3
  speed : ∀ i, i ≠ 0 → ‖v i‖ ≤ u i
  cap : ∀ i, i ≠ 0 → u i ≤ M

namespace Line
variable {a : ℂ} (s : Line a)
def point (z : ℂ) : Input := fun i => affine a (s.x i) (s.v i) z
def R : ℝ := 1/(3*s.M)
theorem radius : 0 < s.R := one_div_pos.mpr (mul_pos (by norm_num) s.pos)
theorem center : s.point a = s.x := by funext i; simp [point,affine]

theorem unit {z : ℂ} (hz : z ∈ closedBall a s.R) : ∀ i, ‖s.point z i‖ ≤ 1 := by
  intro i
  by_cases zero : i = 0
  · subst i
    simpa [point,affine,s.frozen] using s.first
  · have step : ‖z-a‖ ≤ s.R := by rwa [mem_closedBall,dist_eq_norm] at hz
    have mul := mul_le_mul step ((s.speed _ zero).trans (s.cap _ zero))
      (norm_nonneg _) s.radius.le
    have eq : s.R*s.M = 1/3 := by
      have n := s.pos.ne'
      unfold R
      field_simp
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul]
    exact (add_le_add (s.small _ zero) (mul.trans_eq eq)).trans_eq (by norm_num)

theorem constant : Estimate (fun z => s.point z 0) a 1 0 :=
  affine_estimate a s.first (by simp [s.frozen])

theorem component (i : Fin 4) (ne : i ≠ 0) :
    Estimate (fun z => s.point z i) a (2/3) (3/2*s.u i) :=
  affine_estimate a (s.small _ ne) ((s.speed _ ne).trans_eq (by ring))

def rad (e : Power) : ℝ := (2/3:ℝ)^(e.2.1+e.2.2.1+e.2.2.2)
def multiplier (e : Power) : ℝ :=
  3/2*(e.2.1*s.u 1+e.2.2.1*s.u 2+e.2.2.2*s.u 3)

theorem mono (e : Power) :
    Estimate (fun z => monomial (s.point z) e) a (rad e) (s.multiplier e) := by
  have t := (((s.constant.pow e.1).mul ((s.component 1 (by decide)).pow e.2.1)).mul
    ((s.component 2 (by decide)).pow e.2.2.1)).mul ((s.component 3 (by decide)).pow e.2.2.2)
  have f : (e.1:ℝ)*0+e.2.1*(3/2*s.u 1)+e.2.2.1*(3/2*s.u 2)+e.2.2.2*(3/2*s.u 3) =
      s.multiplier e := by unfold multiplier;ring
  rw [f,one_pow,one_mul,←pow_add,←pow_add] at t
  exact t

def term (p : Terms) (i : Index) (z : ℂ) := (value (p i):ℂ)*weights (s.point z) i

theorem term_estimate (p : Terms) (i : Index) :
    Estimate (s.term p i) a (value |p i| * rad (E i)) (s.multiplier (E i)) := by
  have h := (Estimate.const a (value (p i):ℂ)).mul (s.mono (E i))
  rw [zero_add,real_mag,←value_abs] at h
  exact h

def poly (p : Terms) (z : ℂ) := eval p (weights (s.point z))
def cost (p : Terms) :=
  ∑ i, value |p i| * rad (E i) * s.multiplier (E i)

theorem regular (p : Terms) : Differentiable ℂ (s.poly p) :=
  Differentiable.fun_sum (u:=Finset.univ) (A:=s.term p) fun i _ => (s.term_estimate p i).regular

theorem slope (p : Terms) : ‖deriv (s.poly p) a‖ ≤ s.cost p := by
  have eq : s.poly p = fun z => ∑ i, s.term p i z := rfl
  rw [eq,deriv_fun_sum (fun i _ => (s.term_estimate p i).regular a)]
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => (s.term_estimate p i).slope)

end Line

end
end AGlob.Basin.Peak.Grid

/-! Exact weighted row check from the Taylor model. The center derivative
bound charges 3/2 and the analytic remainder charges 3 times the maximal
normalized speed, as in rowbound of check.py. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

open Metric
namespace Line
variable {a : ℂ} (s : Line a)
def projected (p : Model) (w : ℝ) (z : ℂ) := s.poly p.a z/(w:ℂ)
def d (p : Model) (w : ℝ) := deriv (s.poly p.a) a/(w:ℂ)
def rowbound (p : Model) (w : ℝ) := (s.cost p.a + 3*value p.r*s.M)/w

theorem poly_regular (p : Model) (w : ℝ) :
    DiffContOnCl ℂ (s.projected p w) (ball a s.R) := by
  have g : Differentiable ℂ (s.projected p w) := (s.regular p.a).div_const _
  exact ⟨g.differentiableOn,g.continuous.continuousOn⟩

theorem poly_deriv (p : Model) (w : ℝ) : HasDerivAt (s.projected p w) (s.d p w) a :=
  ((s.regular p.a a).hasDerivAt.div_const _)

theorem weighted_error {p : Model} {z y : ℂ} {w : ℝ} (pos : 0 < w)
    (h : Encloses p (s.point z) y) :
    ‖y/(w:ℂ) - s.projected p w z‖ ≤ value p.r/w := by
  rw [projected,←sub_div,norm_div,real_mag,abs_of_pos pos]
  exact div_le_div_of_nonneg_right h pos.le

theorem total (p : Model) {w : ℝ} (pos : 0 < w) :
    |(s.d p w).re| + (value p.r/w)/s.R ≤ s.rowbound p w := by
  have diff := (Complex.abs_re_le_norm (s.d p w)).trans
    (show ‖s.d p w‖ ≤ s.cost p.a/w by
      rw [d,norm_div,real_mag,abs_of_pos pos]
      exact div_le_div_of_nonneg_right (s.slope _) pos.le)
  apply (add_le_add diff (le_refl (value p.r/w/s.R))).trans_eq
  rw [R,rowbound,one_div,div_inv_eq_mul]
  ring

theorem contractive (p : Model) {w : ℝ} (pos : 0 < w) (h : s.rowbound p w < 0.999999) :
    |(s.d p w).re| + (value p.r/w)/s.R < 1 :=
  (s.total p pos).trans_lt (h.trans (by norm_num))

end Line

def tight (p : Model) :=
  value p.r + ∑ i ∈ Finset.univ.erase (0:Index), value |p.a i| * Line.rad (E i)

theorem tight_enclosure {a y : ℂ} (s : Line a) {p : Model} (h : Encloses p s.x y) :
    ‖y-(value (p.a 0):ℂ)‖ ≤ tight p := by
  apply (triangle _ (eval p.a (weights s.x)) _).trans
  apply add_le_add h
  have e : eval p.a (weights s.x) =
      ∑ i ∈ Finset.univ.erase (0:Index), (value (p.a i):ℂ)*weights s.x i +
        (value (p.a 0):ℂ) := by
    have t := Finset.sum_erase_add _ (fun i => (value (p.a i):ℂ)*weights s.x i)
      (Finset.mem_univ (0:Index))
    simpa only [eval,base_weight,mul_one] using t.symm
  rw [e,add_sub_cancel_right]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  have bound := (s.term_estimate p.a i).size
  rw [Line.term,s.center] at bound
  exact bound

end
end AGlob.Basin.Peak.Grid

/-! Rational expressions with real constants. The only side condition
for an inverse is pointwise separation from zero on its specified domain. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

open Metric
inductive Expression {α ι : Type} (D : Set α) (input : ι → α → ℂ) : (α → ℂ) → Prop where
  | const (a : ℝ) : Expression D input (fun _ => (a:ℂ))
  | coord (i : ι) : Expression D input (input i)
  | add {f g} : Expression D input f → Expression D input g →
      Expression D input (fun x => f x + g x)
  | sub {f g} : Expression D input f → Expression D input g →
      Expression D input (fun x => f x - g x)
  | mul {f g} : Expression D input f → Expression D input g →
      Expression D input (fun x => f x * g x)
  | inv {f} : Expression D input f → (∀ x ∈ D, f x ≠ 0) →
      Expression D input (fun x => (f x)⁻¹)

namespace Expression
variable {α ι : Type} {D : Set α} {input : ι → α → ℂ} {f g : α → ℂ}

theorem div (hf : Expression D input f) (hg : Expression D input g) (p : ∀ x ∈ D, g x ≠ 0) :
    Expression D input (fun x => f x/g x) := by
  simp only [div_eq_mul_inv]
  exact hf.mul (hg.inv p)

theorem regular (h : Expression D input f) {z : ℂ → α} {S : Set ℂ}
    (hz : MapsTo z (closure S) D) (v : ∀ i, DiffContOnCl ℂ (fun a => input i (z a)) S) :
    DiffContOnCl ℂ (fun a => f (z a)) S := by
  induction h with
  | const _ => exact diffContOnCl_const
  | coord i => exact v i
  | add _ _ p q => exact p.add q
  | sub _ _ p q => exact p.sub q
  | mul _ _ p q => exact p.smul q
  | inv _ sep p => exact p.inv (fun x hx => sep _ (hz hx))

theorem real (h : Expression D input f) {x : α}
    (v : ∀ i, starRingEnd ℂ (input i x) = input i x) :
    starRingEnd ℂ (f x) = f x := by
  induction h with
  | const _ => simp
  | coord i => exact v i
  | add _ _ p q => rw [map_add,p,q]
  | sub _ _ p q => rw [map_sub,p,q]
  | mul _ _ p q => rw [map_mul,p,q]
  | inv _ _ p => rw [map_inv₀,p]

theorem separated {z : α → Input} {p : Model} (pos : p.enclosure.r < |p.enclosure.c|)
    (cap : ∀ x ∈ D, ∀ i, ‖z x i‖ ≤ 1) (check : ∀ x ∈ D, Encloses p (z x) (f x)) :
    ∀ x ∈ D, f x ≠ 0 := by
  intro x hx
  exact (Model.Holds.disc (check x hx) (basis_unit (cap _ hx)) (base_weight _)).sep pos

end Expression

def Rat (a : ℂ) (r : ℝ) (f : ℂ → ℂ) :=
  Expression (closedBall a r) (fun _ : Unit => fun z : ℂ => z) f
def Vars (i : Option (Fin 4)) (x : ℂ × Input) :=
  match i with
  | none => x.1
  | some j => x.2 j

theorem Rat.regular {a : ℂ} {r : ℝ} {f : ℂ → ℂ} (h : Rat a r f) :
    DiffContOnCl ℂ f (ball a r) := by
  apply Expression.regular (z:=id) h
  · exact fun _ hx => closure_ball_subset_closedBall hx
  · exact fun _ => ⟨differentiableOn_id,continuousOn_id⟩

theorem Rat.real {a : ℂ} {r : ℝ} {f : ℂ → ℂ} (h : Rat a r f) (t : ℝ) :
    starRingEnd ℂ (f t) = f t := Expression.real h (by simp)

theorem on_graphs {D : Set (ℂ × Input)} {Y : ℂ → Input → ℂ}
    (h : Expression D Vars (fun x => Y x.1 x.2)) {a : ℂ} {r : ℝ}
    {y : ℂ → Input} (dy : DiffContOnCl ℂ y (ball a r))
    (bounds : ∀ u ∈ closedBall a r, (u,y u) ∈ D) :
    DiffContOnCl ℂ (fun u => Y u (y u)) (ball a r) := by
  apply Expression.regular (z:=fun u => (u,y u)) h
  · exact fun _ hx => bounds _ (closure_ball_subset_closedBall hx)
  · rintro (_|i)
    · exact ⟨differentiableOn_id,continuousOn_id⟩
    · exact ⟨differentiableOn_pi.mp dy.1 i,continuousOn_pi.mp dy.2 i⟩

end
end AGlob.Basin.Peak.Grid

/-! Bounds for a real return and for its change relative to the input.
The linear input coefficient is subtracted before taking absolute values. -/
namespace AGlob.Basin.Peak.Grid
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1200000
set_option maxRecDepth 8192

def adjusted (p : Model) (h : ℝ) :=
  value p.r + ∑ i ∈ Finset.univ.erase (0:Index),
    |value (p.a i) - (if i=2 then h else 0)| * Line.rad (E i)

def inner (x : Input) := ∀ i, ‖x i‖ ≤ if i = 0 then 1 else 2/3

theorem inner.weight {x : Input} (h : inner x) (i : Index) :
    ‖weights x i‖ ≤ Line.rad (E i) := by
  let s : Line 0 := ⟨x,0,0,1,zero_lt_one,by simpa using h 0,rfl,
    fun j hj => by simpa only [if_neg hj] using h j,by simp,by simp⟩
  have cap := (s.mono (E i)).size
  rw [s.center] at cap
  exact cap

theorem second (x : Input) : weights x 2 = x 1 := by
  rw [weights,show E 2 = (0,1,0,0) from rfl]
  simp [monomial]

theorem increment {x : Input} (hi : inner x) {p : Model} {y : ℂ} (e : Encloses p x y) (h : ℝ) :
    ‖(y-(h:ℂ)*x 1)-(value (p.a 0):ℂ)‖ ≤ adjusted p h := by
  let I := Finset.univ.erase (0:Index)
  let f (i : Index) := (value (p.a i):ℂ)*weights x i
  let g (i : Index) := (((if i=2 then h else 0 : ℝ):ℂ))*weights x i
  have eq : eval p.a (weights x) = ∑ i ∈ I, f i + (value (p.a 0):ℂ) := by
    simpa only [eval,I,f,base_weight,mul_one] using
      (Finset.sum_erase_add _ f (Finset.mem_univ (0:Index))).symm
  have eg : ∑ i ∈ I, g i = (h:ℂ)*x 1 := by
    have mem : (2:Index) ∈ I := Finset.mem_erase.mpr ⟨by decide,Finset.mem_univ _⟩
    rw [Finset.sum_eq_single_of_mem 2 mem]
    · simp [g,second]
    · intro i _ ne
      simp [g,ne]
  have sub : ‖∑ i ∈ I, (f i-g i)‖ ≤ ∑ i ∈ I,
      |value (p.a i)-(if i=2 then h else 0)| * Line.rad (E i) := by
    apply (norm_sum_le _ _).trans
    apply Finset.sum_le_sum
    intro i _
    rw [show f i-g i = ((value (p.a i):ℂ)-((if i=2 then h else 0:ℝ):ℂ))*weights x i
      by rw [sub_mul],norm_mul,complex_dist]
    exact mul_le_mul_of_nonneg_left (hi.weight _) (abs_nonneg _)
  have id : y - (h:ℂ)*x 1 - (value (p.a 0):ℂ) =
      (y-eval p.a (weights x)) + ∑ i ∈ I, (f i-g i) := by
    rw [Finset.sum_sub_distrib,eg,eq]
    ring
  rw [id]
  exact (norm_add_le _ _).trans (add_le_add e sub)

theorem real_range {x : Input} (hi : inner x) {p : Model} {y : ℂ} (e : Encloses p x y) :
    |y.re-value (p.a 0)| ≤ tight p := by
  have b := (Complex.abs_re_le_norm _).trans (increment hi e 0)
  simpa [tight,adjusted] using b

theorem delta_range {x : Input} (hi : inner x) {p : Model} {y : ℂ} (e : Encloses p x y)
    {c h u : ℝ} (eq : u = c+h*(x 1).re) :
    |(y.re-u)-(value (p.a 0)-c)| ≤ adjusted p h := by
  have b := (Complex.abs_re_le_norm _).trans (increment hi e h)
  simp only [Complex.sub_re,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero] at b
  rw [eq,show y.re-(c+h*(x 1).re)-(value (p.a 0)-c) =
    y.re-h*(x 1).re-value (p.a 0) by ring]
  exact b

end
end AGlob.Basin.Peak.Grid

#print axioms AGlob.Basin.Peak.Grid.Estimate.mul
#print axioms AGlob.Basin.Peak.Grid.Estimate.pow
#print axioms AGlob.Basin.Peak.Grid.affine_estimate
#print axioms AGlob.Basin.Peak.Grid.Line.unit
#print axioms AGlob.Basin.Peak.Grid.Line.mono
#print axioms AGlob.Basin.Peak.Grid.Line.regular
#print axioms AGlob.Basin.Peak.Grid.Line.slope
#print axioms AGlob.Basin.Peak.Grid.Line.poly_regular
#print axioms AGlob.Basin.Peak.Grid.Line.poly_deriv
#print axioms AGlob.Basin.Peak.Grid.Line.weighted_error
#print axioms AGlob.Basin.Peak.Grid.Line.total
#print axioms AGlob.Basin.Peak.Grid.Line.contractive
#print axioms AGlob.Basin.Peak.Grid.tight_enclosure
#print axioms AGlob.Basin.Peak.Grid.Expression.regular
#print axioms AGlob.Basin.Peak.Grid.Expression.real
#print axioms AGlob.Basin.Peak.Grid.Expression.separated
#print axioms AGlob.Basin.Peak.Grid.Rat.regular
#print axioms AGlob.Basin.Peak.Grid.on_graphs
#print axioms AGlob.Basin.Peak.Grid.inner.weight
#print axioms AGlob.Basin.Peak.Grid.increment
#print axioms AGlob.Basin.Peak.Grid.real_range
#print axioms AGlob.Basin.Peak.Grid.delta_range
```

### File `AASCoverTests`

```lean
/-
AAS, lower interval. Reduction to one collection of boxes per band.
By @0thomas with Codex (GPT-6). This builds on the section and integer
calculation in desk #17917 and the approach of @rdrd111 in biology PR #590.

The hypothesis AGlob.Basin.Peak.Comparison.BoxCertificates requires the
actual cover and local inequalities. The proof checks the box normalization,
holomorphy from rational expressions, uniform weighted derivative test,
amplitude increment and common corner selection. The numerical calculation
and correspondence of programs with the inequalities remain external.
-/
import AASEventTests
import AASLines

set_option format.width 180

/-! Algebraic certificates for charts and time increments.
The real symmetry and graph regularity are conclusions. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

def RealPack (p : Params) := ∀ i, starRingEnd ℂ (p i) = p i

theorem real_unpack {p : Params} (h : RealPack p) : RealField (unpack p) := by
  intro y
  funext i
  fin_cases i <;> simp [unpack,conjugate,Chart.field,Chart.form,h _]

variable {o : ℂ} {R : ℝ} {c : ℂ → Chart} {x : ℂ → CVec}

def RationalChart (o : ℂ) (R : ℝ) (c : ℂ → Chart) :=
  ∀ i, Grid.Rat o R (fun z => pack (c z) 1 i)

def RationalInput (o : ℂ) (R : ℝ) (x : ℂ → CVec) :=
  ∀ i, Grid.Rat o R (fun z => x z i)

theorem RationalChart.regular (h : RationalChart o R c) : RegularChart c (ball o R) :=
  ⟨differentiableOn_pi.mpr fun i => (h i).regular.1,continuousOn_pi.mpr fun i => (h i).regular.2⟩

theorem RationalInput.regular (h : RationalInput o R x) : DiffContOnCl ℂ x (ball o R) :=
  ⟨differentiableOn_pi.mpr fun i => (h i).regular.1,continuousOn_pi.mpr fun i => (h i).regular.2⟩

theorem RationalChart.real (h : RationalChart o R c) (u : ℝ) : RealField (c u) := by
  have re : RealPack (pack (c u) 1) := fun i => (h i).real u
  have eq : unpack (pack (c u) 1) = c u := by simp [unpack,pack]
  exact eq ▸ real_unpack re

theorem RationalInput.real (h : RationalInput o R x) (u : ℝ) : conjugate (x u) = x u :=
  funext fun i => (h i).real u

inductive Itinerary (a : ℂ) (r : ℝ) (c : ℂ → Chart) (A : ℂ → Set CVec) :
    List (ℂ → ℂ) → (ℂ → Set CVec) → Prop where
  | start : Itinerary a r c A [] A
  | advance {B D : ℂ → Set CVec} {dt : ℂ → ℂ} {l : List (ℂ → ℂ)} {M : ℝ} :
      Itinerary a r c A l B → Grid.Rat a r dt → 0 ≤ M →
      (∀ z ∈ closedBall a r, StepProof (c z) (dt z) (B z) (D z) M) →
      Itinerary a r c A (dt :: l) D

namespace Itinerary
variable {A B : ℂ → Set CVec} {l : List (ℂ → ℂ)}

theorem flight (h : Itinerary o R c A l B) : RawFlight o R c A l B := by
  induction h with
  | start => exact .start
  | advance _ rat pm step ih => exact .advance ih rat.regular pm step

theorem real (h : Itinerary o R c A l B) (u : ℝ) :
    ∀ dt ∈ l, starRingEnd ℂ (dt u) = dt u := by
  induction h with
  | start => simp
  | advance _ rat _ _ ih =>
    intro d hd
    rcases List.mem_cons.mp hd with rfl|e
    · exact rat.real u
    · exact ih d e

end Itinerary

end
end AGlob.Basin.Peak.Comparison

/-! A checked weighted chord. Real rational input, signed increments and
readout are certified algebraically. The Cauchy bound comes from the actual
70-coefficient model on the enlarged box. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

def enlarged (o : ℂ) (R r : ℝ) (B : ℂ → Set CVec) (w : Vec) : Set (ℂ × CVec) :=
  {z | z.1 ∈ closedBall o R ∧ ∃ x ∈ B z.1, ∀ j, ‖z.2 j-x j‖ ≤ r*w j}

structure CheckedRow (φ : Coord → ℝ) (b : ℝ) (z : ℝ → State) (p : ℝ → ℝ) (r l t : ℝ) where
  line : Grid.Line t
  m : ℝ
  M : ℝ
  a : ℝ
  c : ℂ → Chart
  x : ℂ → CVec
  A : ℂ → Set CVec
  B : ℂ → Set CVec
  steps : List (ℂ → ℂ)
  w : Vec
  k : Vec
  Y : ℂ → CVec → ℂ
  W : ℝ
  P : Grid.Model
  pos : 0 < W
  time : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  chart : RationalChart t line.R c
  input : RationalInput t line.R x
  start : ∀ u ∈ closedBall (t:ℂ) line.R, x u ∈ A u
  path : Itinerary t line.R c A steps B
  tube : ∀ u ∈ closedBall (t:ℂ) line.R, ∀ v ∈ B u, TimeTube (c u) v r M w k
  value : ∀ u ∈ closedBall (t:ℂ) line.R, ∀ v ∈ B u, ‖(c u).field v 1‖ ≤ a
  center : ∀ u ∈ closedBall (t:ℂ) line.R, ∀ v ∈ B u, ((c u).accel v 1).re ≤ -m
  formula : Grid.Expression (enlarged t line.R r B w) Grid.Vars (fun u => Y u.1 u.2)
  model : ∀ u ∈ closedBall (t:ℂ) line.R, ∀ v ∈ B u, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → Grid.Encloses P (line.point u) (Y u y)
  small : line.rowbound P W < 0.999999
  represents : ∀ u ∈ Icc (0:ℝ) l, (u:ℂ) ∈ closedBall (t:ℂ) line.R →
    ∃ units : Units, c u = units.chart b ∧ x u = units.coord b (z u) ∧ Ends u steps (p u) ∧
      ∀ v : State, φ (read b v) = (Y u (units.coord b v)/(W:ℂ)).re

namespace CheckedRow
variable {φ : Coord → ℝ} {b r l t : ℝ} {z : ℝ → State} {p : ℝ → ℝ}
  (h : CheckedRow φ b z p r l t)

def data : ChordData φ b z p r l t where
  R := h.line.R
  m := h.m
  M := h.M
  a := h.a
  ε := Grid.value h.P.r/h.W
  c := h.c
  x := h.x
  A := h.A
  B := h.B
  steps := h.steps
  w := h.w
  k := h.k
  Y := fun u y => h.Y u y / (h.W:ℂ)
  P := h.line.projected h.P h.W
  d := h.line.d h.P h.W
  pos := h.line.radius
  time := h.time
  slope := h.slope
  second := h.second
  initial := h.initial
  strict := h.strict
  room := h.room
  chart := h.chart.regular
  input := ⟨h.input.regular,h.start⟩
  flight := h.path.flight
  tube := h.tube
  value := h.value
  center := h.center
  real := fun u _ => ⟨h.chart.real u,h.input.real u,h.path.real u⟩
  output := by
    intro y dy v
    have e : Grid.Expression (enlarged t h.line.R r h.B h.w) Grid.Vars
        (fun u => h.Y u.1 u.2 / (h.W:ℂ)) :=
      h.formula.div (.const h.W) (fun _ _ => Complex.ofReal_ne_zero.mpr h.pos.ne')
    exact Grid.on_graphs (Y:=fun u y => h.Y u y / (h.W:ℂ)) e dy (fun u hu => ⟨hu,v _ hu⟩)
  poly := h.line.poly_regular _ _
  deriv := h.line.poly_deriv _ _
  error := fun u hu v hv y w =>
    h.line.weighted_error h.pos (h.model u (sphere_subset_closedBall hu) v hv y w)
  small := h.line.contractive _ h.pos h.small
  represents := h.represents

theorem row {S : Set Coord} (hb : b ∈ Ioo (0:ℝ) 1)
    (test : ∀ u ∈ Icc (0:ℝ) l, InNonnegOrthant (z u) ∧ Bracket b (z u) (p u) r S)
    (v : CheckedRow φ b z p r l t) :
    Nonempty (NewtonRow (fun u => φ (atPeak b (z u) (p u) r)) l t) :=
  v.data.row hb test
end CheckedRow

end
end AGlob.Basin.Peak.Comparison

/-! Concrete boxes, the predicted time polynomial and the weighted
max norm. The normalization matches the four variables in check.py. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

def weighted (μ : ℝ) (p : 0 < μ) : Coord ≃L[ℝ] Coord where
  toFun := fun u => (u.1,u.2.1/μ,u.2.2/(2/5*μ))
  invFun := fun u => (u.1,u.2.1*μ,u.2.2*(2/5*μ))
  left_inv := by
    intro u
    have q : 0 < 2/5*μ := by positivity
    simp [div_mul_cancel₀ _ p.ne',div_mul_cancel₀ _ q.ne']
  right_inv := by
    intro u
    have q : 0 < 2/5*μ := by positivity
    simp [mul_div_cancel_right₀ _ p.ne',mul_div_cancel_right₀ _ q.ne']
  map_add' := by intros;simp [add_div]
  map_smul' := by intros;simp [mul_div_assoc]
  continuous_toFun := by fun_prop
  continuous_invFun := by fun_prop

def coords (v : Input) : Vec := ![v.1,v.2.1,v.2.2.1,v.2.2.2]
def enlargedWidth (a b : Input) (i : Fin 4) :=
  if i = 0 then (coords b i-coords a i)/2 else 3*(coords b i-coords a i)/4
def zeta (a b v : Input) : CVec := fun i =>
  ((coords v i-(coords a i+coords b i)/2)/enlargedWidth a b i : ℝ)
def clock (a b : Input) (p : Grid.Terms) (v : Input) :=
  (Grid.eval p (Grid.weights (zeta a b v))).re

theorem clock_cont (a b : Input) (p : Grid.Terms) : Continuous (clock a b p) := by
  have z (i : Fin 4) : Continuous (fun v => zeta a b v i) := by
    fin_cases i <;> simp [zeta,coords] <;> fun_prop
  unfold clock Grid.eval Grid.weights Grid.monomial
  apply Complex.continuous_re.comp
  apply continuous_finsetSum
  intro i _
  exact continuous_const.mul ((((z 0).pow _).mul ((z 1).pow _)).mul
    ((z 2).pow _) |>.mul ((z 3).pow _))

theorem rect_convex (a b : Input) : Convex ℝ (Icc a b) := by
  intro u hu v hv s t hs ht eq
  have cmp {x y l r : ℝ} (p : l ≤ x) (q : x ≤ r) (a : l ≤ y) (b : y ≤ r) :
      s • x+t • y ∈ Icc l r := convex_Icc _ _ ⟨p,q⟩ ⟨a,b⟩ hs ht eq
  have d0 := cmp hu.1.1 hu.2.1 hv.1.1 hv.2.1
  have d1 := cmp hu.1.2.1 hu.2.2.1 hv.1.2.1 hv.2.2.1
  have d2 := cmp hu.1.2.2.1 hu.2.2.2.1 hv.1.2.2.1 hv.2.2.2.1
  have d3 := cmp hu.1.2.2.2 hu.2.2.2.2 hv.1.2.2.2 hv.2.2.2.2
  exact ⟨⟨d0.1,d1.1,d2.1,d3.1⟩,d0.2,d1.2,d2.2,d3.2⟩

theorem normalization {a b v : Input} (hw : ∀ i, 0 < enlargedWidth a b i)
    (h : v ∈ Icc a b) (i : Fin 4) :
    ‖zeta a b v i‖ ≤ if i = 0 then 1 else 2/3 := by
  have l : coords a i ≤ coords v i := by
    fin_cases i
    · exact h.1.1
    · exact h.1.2.1
    · exact h.1.2.2.1
    · exact h.1.2.2.2
  have u : coords v i ≤ coords b i := by
    fin_cases i
    · exact h.2.1
    · exact h.2.2.1
    · exact h.2.2.2.1
    · exact h.2.2.2.2
  rw [zeta,Complex.norm_real,Real.norm_eq_abs,abs_div,abs_of_pos (hw i),div_le_iff₀ (hw i),abs_le]
  unfold enlargedWidth
  split <;> constructor <;> linarith only [l,u]

end
end AGlob.Basin.Peak.Comparison

/-! The exact chord speeds and radii used in rowbound of check.py.
The zeroth coordinate is a parameter and does not change. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

def axisWeight (μ : ℝ) : Vec := ![0,1,μ,2/5*μ]
def speed (a b : Input) (μ : ℝ) (i : Fin 4) := axisWeight μ i / enlargedWidth a b i
def speedMax (a b : Input) (μ : ℝ) := max (speed a b μ 1) (max (speed a b μ 2) (speed a b μ 3))

theorem speed_le (a b : Input) (μ : ℝ) (i : Fin 4) (ne : i ≠ 0) :
    speed a b μ i ≤ speedMax a b μ := by
  fin_cases i
  · exact False.elim (ne rfl)
  · exact le_max_left _ _
  · exact (le_max_left _ _).trans (le_max_right _ _)
  · exact (le_max_right _ _).trans (le_max_right _ _)

theorem speed_pos {a b : Input} (hw : ∀ i, 0 < enlargedWidth a b i) (μ : ℝ) :
    0 < speedMax a b μ :=
  lt_of_lt_of_le (div_pos (show 0 < axisWeight μ 1 from zero_lt_one) (hw 1))
    (speed_le a b μ 1 (by decide))

theorem weighted_component {x y w l : ℝ} (p : 0 < w) (h : dist (x/w) (y/w) ≤ l) :
    |y-x| ≤ w*l := by
  rw [dist_comm,Real.dist_eq,←sub_div,abs_div,abs_of_pos p,div_le_iff₀ p,mul_comm] at h
  exact h

theorem coord_speed (u v : Coord) {μ : ℝ} (pos : 0 < μ) (i : Fin 4) :
    |coords (0,v-u) i| ≤ axisWeight μ i * dist (weighted μ pos u) (weighted μ pos v) := by
  let l := dist (weighted μ pos u) (weighted μ pos v)
  have m1 : dist u.1 v.1 ≤ l := le_max_left _ _
  have m2 : dist (u.2.1/μ) (v.2.1/μ) ≤ l := (le_max_left _ _).trans (le_max_right _ _)
  have m3 : dist (u.2.2/(2/5*μ)) (v.2.2/(2/5*μ)) ≤ l :=
    (le_max_right _ _).trans (le_max_right _ _)
  fin_cases i
  · simp [coords,axisWeight]
  · change |v.1-u.1| ≤ 1*l
    rwa [one_mul,←Real.dist_eq,dist_comm]
  · exact weighted_component pos m2
  · exact weighted_component (w:=2/5*μ) (by positivity) m3

def direction (a b : Input) (u v : Coord) (l : ℝ) : CVec := fun i =>
  ((coords (0,v-u) i/l/enlargedWidth a b i:ℝ):ℂ)

theorem direction_bound {a b : Input} {u v : Coord} {μ : ℝ} (pos : 0 < μ)
    (hw : ∀ i, 0 < enlargedWidth a b i) (ne : u ≠ v) (i : Fin 4) :
    ‖direction a b u v (dist (weighted μ pos u) (weighted μ pos v)) i‖ ≤ speed a b μ i := by
  have d := dist_pos.mpr ((weighted μ pos).injective.ne ne)
  rw [direction,Complex.norm_real,Real.norm_eq_abs,abs_div,abs_of_pos (hw _),abs_div,
    abs_of_pos d,speed,div_le_div_iff_of_pos_right (hw _),div_le_iff₀ d]
  exact coord_speed u v pos i

def sectionLine {a b : Input} {β μ : ℝ} {u v : Coord} {t : ℝ} (pos : 0 < μ)
    (hw : ∀ i, 0 < enlargedWidth a b i) (hu : (β,u) ∈ Icc a b) (hv : (β,v) ∈ Icc a b)
    (ne : u ≠ v) (ht : t ∈ Icc 0 (dist (weighted μ pos u) (weighted μ pos v))) :
    Grid.Line (t:ℂ) := by
  let l := dist (weighted μ pos u) (weighted μ pos v)
  have d := dist_pos.mpr ((weighted μ pos).injective.ne ne)
  have cap := normalization hw (chord_inside (rect_convex a b) hu hv d ht)
  exact ⟨zeta a b (β,chord u v l t),direction a b u v l,speed a b μ,speedMax a b μ,
    speed_pos hw μ,by simpa [l] using cap 0,by simp [direction,coords],
    fun i hi => by simpa only [if_neg hi] using cap i,
    fun i _ => direction_bound pos hw ne i,speed_le a b μ⟩

theorem section_point {a b : Input} {β μ : ℝ} {u v : Coord} {t : ℝ} (pos : 0 < μ)
    (hw : ∀ i, 0 < enlargedWidth a b i) (hu : (β,u) ∈ Icc a b) (hv : (β,v) ∈ Icc a b)
    (ne : u ≠ v) (ht : t ∈ Icc 0 (dist (weighted μ pos u) (weighted μ pos v))) (s : ℝ) :
    (sectionLine pos hw hu hv ne ht).point s =
      zeta a b (β,chord u v (dist (weighted μ pos u) (weighted μ pos v)) s) := by
  funext i
  fin_cases i <;>
    simp [Grid.Line.point,Grid.affine,sectionLine,zeta,coords,direction,chord] <;> ring

end
end AGlob.Basin.Peak.Comparison

/-! Substitution of complex chords in expressions on the full input
polydisc. This moves all analytic tests back to the single box calculation. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

theorem substitute {α ι β κ : Type} {D : Set α} {E : Set β} {x : ι → α → ℂ}
    {y : κ → β → ℂ} {f : α → ℂ} (h : Grid.Expression D x f) {v : β → α} (inside : MapsTo v E D)
    (coord : ∀ i, Grid.Expression E y (fun z => x i (v z))) :
    Grid.Expression E y (fun z => f (v z)) := by
  induction h with
  | const _ => exact .const _
  | coord i => exact coord i
  | add _ _ p q => exact p.add q
  | sub _ _ p q => exact p.sub q
  | mul _ _ p q => exact p.mul q
  | inv _ sep p => exact p.inv (fun _ hz => sep _ (inside hz))

def polydisc : Set CVec := {x | ∀ i, ‖x i‖ ≤ 1}
def algebraic (f : CVec → ℂ) := Grid.Expression polydisc (fun i z => z i) f
def fullVars (i : Fin 4 ⊕ Fin 4) (x : CVec × CVec) :=
  Sum.elim (fun j => x.1 j) (fun j => x.2 j) i
def expanded (r : ℝ) (B : CVec → Set CVec) (w : Vec) : Set (CVec × CVec) :=
  {z | z.1 ∈ polydisc ∧ ∃ x ∈ B z.1, ∀ j, ‖z.2 j-x j‖ ≤ r*w j}

structure Slice (t : ℝ) extends Grid.Line t where
  real_x : ∀ i, ∃ u : ℝ, x i = u
  real_v : ∀ i, ∃ u : ℝ, v i = u

namespace Slice
variable {t : ℝ} (s : Slice t)

theorem coords (i : Fin 4) : Grid.Rat t s.R (fun z => s.point z i) := by
  have v : Grid.Rat t s.R (fun z => z) := .coord ()
  obtain ⟨x,hx⟩ := s.real_x i
  obtain ⟨y,hy⟩ := s.real_v i
  simp only [Grid.Line.point,Grid.affine,hx,hy]
  exact .add (.const x) (.mul (Grid.Expression.sub v (.const t)) (.const y))

theorem restrict {f : CVec → ℂ} (h : algebraic f) :
    Grid.Rat t s.R (fun z => f (s.point z)) :=
  substitute h (v:=s.point) (fun _ hz => s.unit hz) s.coords

theorem output {r : ℝ} {w : Vec} {B : CVec → Set CVec} {Y : CVec → CVec → ℂ}
    (h : Grid.Expression (expanded r B w) fullVars (fun u => Y u.1 u.2)) :
    Grid.Expression (enlarged t s.R r (fun z => B (s.point z)) w) Grid.Vars
      (fun z => Y (s.point z.1) z.2) := by
  apply substitute h (v:=fun z : ℂ × CVec => (s.point z.1,z.2))
  · exact fun _ hz => ⟨s.unit hz.1,hz.2⟩
  · rintro (i|i)
    · exact substitute (s.coords i) (v:=Prod.fst) (fun _ hz => hz.1)
        (fun _ => Grid.Expression.coord none)
    · exact .coord (some i)

end Slice

def boxSlice {a b : Input} {β μ : ℝ} {u v : Coord} {t : ℝ} (pos : 0 < μ)
    (hw : ∀ i, 0 < enlargedWidth a b i) (hu : (β,u) ∈ Icc a b) (hv : (β,v) ∈ Icc a b)
    (ne : u ≠ v) (ht : t ∈ Icc 0 (dist (weighted μ pos u) (weighted μ pos v))) :
    Slice t := ⟨sectionLine pos hw hu hv ne ht,fun _ => ⟨_,rfl⟩,fun _ => ⟨_,rfl⟩⟩

end
end AGlob.Basin.Peak.Comparison

/-! One certificate per step on the full box. The same schedule certifies
real evolution and every complex chord. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

inductive Schedule (c : CVec → Chart) (A : CVec → Set CVec) :
    List (CVec → ℂ) → (CVec → Set CVec) → Prop where
  | start : Schedule c A [] A
  | advance {B D : CVec → Set CVec} {dt : CVec → ℂ} {l : List (CVec → ℂ)} {M : ℝ} :
      Schedule c A l B → algebraic dt → 0 ≤ M →
      (∀ z ∈ polydisc, StepProof (c z) (dt z) (B z) (D z) M) →
      Schedule c A (dt :: l) D

inductive Stamps (z : CVec) : List (CVec → ℂ) → ℝ → Prop where
  | start : Stamps z [] 0
  | next {l : List (CVec → ℂ)} {t h : ℝ} {dt : CVec → ℂ} :
      Stamps z l t → dt z = (h:ℂ) → 0 ≤ t+h → Stamps z (dt :: l) (t+h)

variable {c : CVec → Chart} {A B : CVec → Set CVec} {l : List (CVec → ℂ)}
  {z : CVec} {p t : ℝ}

theorem Schedule.slice (h : Schedule c A l B) (s : Slice t) :
    Itinerary t s.R (fun u => c (s.point u)) (fun u => A (s.point u))
      (l.map fun dt u => dt (s.point u)) (fun u => B (s.point u)) := by
  induction h with
  | start => exact .start
  | advance _ rat pm step ih =>
    exact .advance ih (s.restrict rat) pm (fun u hu => step _ (s.unit hu))

theorem Stamps.slice (h : Stamps z l p) (s : Slice t) {u : ℂ} (e : s.point u = z) :
    Ends u (l.map fun dt r => dt (s.point r)) p := by
  induction h with
  | start => exact .start
  | next _ time pos ih =>
    exact .next ih (by simp only [e,time]) pos

theorem Schedule.track (h : Schedule c A l B) (hz : z ∈ polydisc) (p0 : Stamps z l p) :
    RealTrack (c z) (A z) p (B z) := by
  induction h generalizing p with
  | start =>
    cases p0
    exact .start
  | advance _ _ pm step ih =>
    cases p0 with
    | next prev time pos => exact .next (ih prev) pos pm (time ▸ step z hz)

theorem normalized_input {a b v : Input} (hw : ∀ i, 0 < enlargedWidth a b i)
    (h : v ∈ Icc a b) : zeta a b v ∈ polydisc := by
  intro i
  exact (normalization hw h i).trans (by split <;> norm_num)

def boxCost (a b : Input) (μ : ℝ) (p : Grid.Terms) : ℝ :=
  ∑ i, Grid.value |p i| * Grid.Line.rad (Grid.E i) *
    (3/2*((Grid.E i).2.1*speed a b μ 1+(Grid.E i).2.2.1*speed a b μ 2+
      (Grid.E i).2.2.2*speed a b μ 3))

def boxBound (a b : Input) (μ : ℝ) (p : Grid.Model) (i : Fin 4) :=
  (boxCost a b μ p.a + 3*Grid.value p.r*speedMax a b μ)/axisWeight μ i

theorem bound_identity {a b : Input} {β μ : ℝ} {u v : Coord} (pos : 0 < μ)
    (hw : ∀ i, 0 < enlargedWidth a b i) (hu : (β,u) ∈ Icc a b) (hv : (β,v) ∈ Icc a b)
    (ne : u ≠ v) (ht : t ∈ Icc 0 (dist (weighted μ pos u) (weighted μ pos v)))
    (P : Grid.Model) (i : Fin 4) :
    (sectionLine pos hw hu hv ne ht).rowbound P (axisWeight μ i) = boxBound a b μ P i := rfl

end
end AGlob.Basin.Peak.Comparison

/-! The contraction image and clock checks of verify_leaf. The first
coordinate can be certified by either an absolute or an increment bound. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

open Grid (value tight adjusted)

def axisCenter (a b : Input) := (coords a 1 + coords b 1)/2

structure InteriorChecks (D : Band) (a b : Input) (P : Fin 4 → Grid.Model) : Prop where
  low : D.l < value ((P 1).a 0) - tight (P 1) ∨
    0 < value ((P 1).a 0)-axisCenter a b - adjusted (P 1) (enlargedWidth a b 1)
  high : value ((P 1).a 0)+tight (P 1) < D.h ∨
    value ((P 1).a 0)-axisCenter a b + adjusted (P 1) (enlargedWidth a b 1) < 0
  side : |value ((P 2).a 0)| + tight (P 2) < D.ds
  other : |value ((P 3).a 0)| + tight (P 3) < D.dt

theorem side_bound {x : CVec} {d : ℝ} {y : ℂ} {p : Grid.Model}
    (hi : Grid.inner x) (h : Grid.Encloses p x y) (c : |value (p.a 0)| + tight p < d) :
    y.re ∈ Ioo (-d) d := by
  obtain ⟨l,u⟩ := abs_le.mp (Grid.real_range hi h)
  exact ⟨by linarith only [c,l,neg_le_abs (value (p.a 0))],
    by linarith only [c,u,le_abs_self (value (p.a 0))]⟩

theorem axis_identity {a b : Input} (hw : ∀ i, 0 < enlargedWidth a b i) (v : Input) :
    v.2.1 = axisCenter a b+enlargedWidth a b 1*(zeta a b v 1).re := by
  rw [zeta,Complex.ofReal_re,mul_div_cancel₀ _ (hw _).ne',axisCenter,add_sub_cancel]
  rfl

theorem InteriorChecks.inside {D : Band} {a b v : Input} {P : Fin 4 → Grid.Model}
    {y : CVec} {u : Coord} (h : InteriorChecks D a b P) (hw : ∀ i, 0 < enlargedWidth a b i)
    (hv : v ∈ Icc a b) (init : v.2 ∈ D.rect)
    (image : ∀ i : Fin 4, i ≠ 0 → Grid.Encloses (P i) (zeta a b v) (y i))
    (eq : ∀ i : Fin 4, i ≠ 0 → coords (0,u) i = (y i).re) : u ∈ D.middle := by
  have hi : Grid.inner (zeta a b v) := normalization hw hv
  have s1 : u.1 = (y 1).re := eq 1 (by decide)
  have s2 : u.2.1 = (y 2).re := eq 2 (by decide)
  have s3 : u.2.2 = (y 3).re := eq 3 (by decide)
  have e := image 1 (by decide)
  obtain ⟨l,r⟩ := abs_le.mp (Grid.real_range hi e)
  obtain ⟨l',r'⟩ := abs_le.mp (Grid.delta_range hi e (axis_identity hw v))
  refine ⟨⟨?_,?_⟩,s2.symm ▸ side_bound hi (image 2 (by decide)) h.side,
    s3.symm ▸ side_bound hi (image 3 (by decide)) h.other⟩
  · rcases h.low with p|p
    · linarith only [l,p,s1]
    · linarith only [l',p,s1,init.1.1]
  · rcases h.high with p|p
    · linarith only [r,p,s1]
    · linarith only [r',p,s1,init.1.2]

theorem time_test {a b v : Input} {T : Grid.Model} (hw : ∀ i, 0 < enlargedWidth a b i)
    (hv : v ∈ Icc a b) (bound : 1 < value (T.enclosure.c - T.enclosure.r)) :
    1 ≤ clock a b T.a v - value T.r := by
  have unit := Grid.basis_unit (normalized_input hw hv)
  have e := (Grid.Model.polynomial_holds T (Grid.weights (zeta a b v))).disc unit
    (Grid.base_weight _)
  have m := (Complex.abs_re_le_norm _).trans e
  simp only [Grid.Model.polynomial,Grid.Model.enclosure,Grid.Disc.center,
    Complex.sub_re,Complex.ofReal_re,Grid.value_sub,Grid.value_add,zero_add] at m bound
  unfold clock
  linarith only [(abs_le.mp m).1,bound]

end
end AGlob.Basin.Peak.Comparison

/-! A single contracting leaf. All checks on the unit polydisc are
shared. The real box data concern algebraic identities and signs only. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

structure ContractLeaf (D : Band) (μ : ℝ) where
  lo : Input
  hi : Input
  T : Grid.Model
  P : Fin 4 → Grid.Model
  m : ℝ
  M : ℝ
  a : ℝ
  r : ℝ
  c : CVec → Chart
  x : CVec → CVec
  A : CVec → Set CVec
  B : CVec → Set CVec
  steps : List (CVec → ℂ)
  w : Vec
  k : Vec
  Y : Fin 4 → CVec → CVec → ℂ
  widths : ∀ i, 0 < enlargedWidth lo hi i
  start : ∀ v ∈ live (Icc lo hi), v.2 ∈ D.rect ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2
  time : 1 < Grid.value (T.enclosure.c-T.enclosure.r)
  radius : r = Grid.value T.r
  pos : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  chart : ∀ i, algebraic (fun z => pack (c z) 1 i)
  input : ∀ i, algebraic (fun z => x z i)
  init : ∀ z ∈ polydisc, x z ∈ A z
  path : Schedule c A steps B
  tube : ∀ z ∈ polydisc, ∀ v ∈ B z, TimeTube (c z) v r M w k
  value : ∀ z ∈ polydisc, ∀ v ∈ B z, ‖(c z).field v 1‖ ≤ a
  center : ∀ z ∈ polydisc, ∀ v ∈ B z, ((c z).accel v 1).re ≤ -m
  guard : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec, (∀ j, ‖y j-v j‖ ≤ r*w j) →
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube (c z) y ρ M w k ∧ ((c z).accel y 1).re + ρ*M < 0
  formula : ∀ i, i ≠ 0 → Grid.Expression (expanded r B w) fullVars (fun u => Y i u.1 u.2)
  model : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → ∀ i, i ≠ 0 → Grid.Encloses (P i) z (Y i z y)
  small : ∀ i, i ≠ 0 → boxBound lo hi μ (P i) i < 0.999999
  interior : InteriorChecks D lo hi P
  represents : ∀ v ∈ live (Icc lo hi), let z := zeta lo hi v
    ∃ units : Units, c z = units.chart v.1 ∧ x z = units.coord v.1 (startAt v) ∧
      Stamps z steps (clock lo hi T.a v) ∧ ∀ y : State, ∀ i : Fin 4, i ≠ 0 →
        coords (0,read v.1 y) i = (Y i z (units.coord v.1 y)).re

namespace ContractLeaf
variable {D : Band} {μ : ℝ} (h : ContractLeaf D μ)

theorem time_ok {v : Input} (hv : v ∈ live (Icc h.lo h.hi)) :
    1 ≤ clock h.lo h.hi h.T.a v-h.r := by
  rw [h.radius]
  exact time_test h.widths hv.1 h.time

theorem point {v : Input} (hv : v ∈ live (Icc h.lo h.hi)) :
    ∃ d : BoxCheck v.1 (startAt v) (clock h.lo h.hi h.T.a v) h.r D.middle, d.Guard := by
  let z := zeta h.lo h.hi v
  have hz : z ∈ polydisc := normalized_input h.widths hv.1
  obtain ⟨units,cfg,init,time,eq⟩ := h.represents v hv
  have rep : ∀ x ∈ h.B z, ∀ y : State, (∀ i, ‖units.coord v.1 y i - x i‖ ≤ h.r*h.w i) →
      read v.1 y ∈ D.middle := by
    intro x hx y cap
    exact h.interior.inside (y:=fun i => h.Y i z (units.coord v.1 y)) h.widths hv.1
      (h.start v hv).1 (h.model z hz x hx _ cap) (eq y)
  have st : units.coord v.1 (startAt v) ∈ h.A z := init ▸ h.init _ hz
  have path : RealTrack (units.chart v.1) (h.A z) (clock h.lo h.hi h.T.a v) (h.B z) :=
    cfg ▸ h.path.track hz time
  have tu := h.tube z hz
  have neg := h.center z hz
  have small := h.value z hz
  have guard := h.guard z hz
  change h.c z = units.chart v.1 at cfg
  rw [cfg] at tu neg small guard
  exact ⟨⟨units,h.A z,h.B z,h.M,h.m,h.w,h.k,st,path,
    zero_lt_one.trans_le (h.time_ok hv),h.second,tu,h.strict,neg,
    fun x hx => (small x hx).trans_lt h.room,rep⟩,guard⟩

def tile : TileCheck D where
  box := Icc h.lo h.hi
  closed := isClosed_Icc
  convex := rect_convex _ _
  p := clock h.lo h.hi h.T.a
  r := h.r
  cont := (clock_cont _ _ _).continuousOn
  start := h.start
  time := fun _ hv => h.time_ok hv
  test := fun _ hv => h.point hv

end ContractLeaf

end
end AGlob.Basin.Peak.Comparison

/-! The bound on each weighted output row, uniform in the chord and
its center, is precisely the single box-level check on that row. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

theorem axisWeight_pos {μ : ℝ} (pos : 0 < μ) (i : Fin 4) (ne : i ≠ 0) : 0 < axisWeight μ i := by
  fin_cases i
  · exact False.elim (ne rfl)
  · exact zero_lt_one
  · exact pos
  · exact mul_pos (by norm_num) pos

theorem weighted_read {μ : ℝ} (pos : 0 < μ) {i : Fin 4} (ne : i ≠ 0)
    {u : Coord} {y : ℂ} (e : coords (0,u) i = y.re) :
    coords (0,weighted μ pos u) i = (y/(axisWeight μ i:ℂ)).re := by
  rw [Complex.div_ofReal_re,←e]
  fin_cases i
  · exact False.elim (ne rfl)
  · simp [coords,axisWeight,weighted]
  · rfl
  · rfl

namespace ContractLeaf
variable {D : Band} {μ β : ℝ} (h : ContractLeaf D μ) {u v : Coord}

theorem side (pos : 0 < μ) (hb : β ∈ Ioo (0:ℝ) 1) (hu : (β,u) ∈ h.tile.box)
    (hv : (β,v) ∈ h.tile.box) (ne : u ≠ v) (i : Fin 4) (hi : i ≠ 0) :
    h.tile.side (fun x => coords (0,weighted μ pos x) i) β u v
      (dist (weighted μ pos u) (weighted μ pos v)) := by
  let l := dist (weighted μ pos u) (weighted μ pos v)
  have pl : 0 < l := dist_pos.mpr ((weighted μ pos).injective.ne ne)
  have iu : (β,u) ∈ Icc h.lo h.hi := hu
  have iv : (β,v) ∈ Icc h.lo h.hi := hv
  intro t ht
  let s := boxSlice pos h.widths iu iv ne ht
  have norm (z : ℂ) (hz : z ∈ closedBall (t:ℂ) s.R) : s.point z ∈ polydisc := s.unit hz
  have data : CheckedRow (fun x => coords (0,weighted μ pos x) i) β
      (fun r => startAt (β,chord u v l r)) (fun r => h.tile.p (β,chord u v l r)) h.tile.r l t := by
    refine ⟨s.toLine,h.m,h.M,h.a,fun z => h.c (s.point z),fun z => h.x (s.point z),
      fun z => h.A (s.point z),fun z => h.B (s.point z),h.steps.map (fun dt z => dt (s.point z)),
      h.w,h.k,fun z => h.Y i (s.point z),axisWeight μ i,h.P i,axisWeight_pos pos i hi,h.pos,h.slope,
      h.second,h.initial,h.strict,h.room,fun j => s.restrict (h.chart j),
      fun j => s.restrict (h.input j),fun z hz => h.init _ (norm z hz),h.path.slice s,
      fun z hz => h.tube _ (norm z hz),fun z hz => h.value _ (norm z hz),
      fun z hz => h.center _ (norm z hz),s.output (h.formula i hi),
      fun z hz q hq y w => h.model _ (norm z hz) q hq y w i hi,h.small i hi,?_⟩
    intro r hr _
    have live_in : (β,chord u v l r) ∈ live (Icc h.lo h.hi) :=
      ⟨chord_inside (rect_convex _ _) iu iv pl hr,hb⟩
    obtain ⟨units,cfg,init,time,eq⟩ := h.represents _ live_in
    have e : s.point r = zeta h.lo h.hi (β,chord u v l r) :=
      section_point pos h.widths iu iv ne ht r
    refine ⟨units,?_,?_,time.slice s e,?_⟩
    · rw [e];exact cfg
    · rw [e];exact init
    · intro y
      rw [e]
      exact weighted_read pos hi (eq y i hi)
  exact ⟨data.data⟩

theorem edges (pos : 0 < μ) (hb : β ∈ Ioo (0:ℝ) 1) (hu : (β,u) ∈ h.tile.box)
    (hv : (β,v) ∈ h.tile.box) (ne : u ≠ v) : h.tile.edges (weighted μ pos) β u v :=
  ⟨h.side pos hb hu hv ne 1 (by decide),h.side pos hb hu hv ne 2 (by decide),
   h.side pos hb hu hv ne 3 (by decide)⟩

end ContractLeaf

end
end AGlob.Basin.Peak.Comparison

/-! Each band has one finite collection of contracting boxes. At a
nonempty intersection one clock comparison suffices, at its lower corner. -/
namespace AGlob.Basin.Peak.Comparison
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192
open Metric TimeTube Analytic Bio.oncolytic_virotherapy_abernathy_conjecture

variable {D : Band} {μ β : ℝ} {row : Row}

def cornerCheck (p q : ContractLeaf D μ) : Prop :=
  p.lo ≤ q.hi → q.lo ≤ p.hi →
    let a := p.lo ⊔ q.lo
    |clock p.lo p.hi p.T.a a - clock q.lo q.hi q.T.a a| +
      Grid.value p.T.r + Grid.value q.T.r < 0.00191

theorem corner_agree {p q : ContractLeaf D μ} (c : cornerCheck p q)
    (pl : p.lo.1 ∈ Ioo (0:ℝ) 1) (ql : q.lo.1 ∈ Ioo (0:ℝ) 1)
    (h : (live p.tile.box ∩ live q.tile.box).Nonempty) :
    ∃ a ∈ live p.tile.box ∩ live q.tile.box,
      |p.tile.p a-q.tile.p a|+p.tile.r+q.tile.r ≤ 0.00191 := by
  obtain ⟨v,hp,hq⟩ := h
  have lu : p.lo ≤ q.hi := hp.1.1.trans hq.1.2
  have ul : q.lo ≤ p.hi := hq.1.1.trans hp.1.2
  have both : p.lo ⊔ q.lo ≤ v := sup_le hp.1.1 hq.1.1
  have alive : (p.lo ⊔ q.lo).1 ∈ Ioo (0:ℝ) 1 :=
    ⟨pl.1.trans_le (le_max_left _ _),max_lt pl.2 ql.2⟩
  refine ⟨p.lo ⊔ q.lo,⟨⟨⟨le_sup_left,both.trans hp.1.2⟩,alive⟩,
    ⟨⟨le_sup_right,both.trans hq.1.2⟩,alive⟩⟩,?_⟩
  have d := (c lu ul).le
  rw [←p.radius,←q.radius] at d
  exact d

structure BandCover (row : Row) (D : Band) where
  μ : ℝ
  pos : 0 < μ
  tiles : Set (ContractLeaf D μ)
  finite : tiles.Finite
  left : ∀ p ∈ tiles, p.lo.1 ∈ Ioo (0:ℝ) 1
  covers : ∀ β, row.covers β → ∀ u ∈ D.rect, ∃ p ∈ tiles, (β,u) ∈ Icc p.lo p.hi
  crossings : ∀ p ∈ tiles, ∀ q ∈ tiles, p ≠ q → cornerCheck p q

def BandCover.cover (h : BandCover row D) (hb : β ∈ Ioo (0:ℝ) 1) (cut : row.covers β) :
    CoverCheck β D where
  tiles := ContractLeaf.tile '' h.tiles
  finite := h.finite.image _
  weight := weighted h.μ h.pos
  covers := by
    intro u hu
    obtain ⟨p,hp,e⟩ := h.covers β cut u hu
    exact ⟨p.tile,mem_image_of_mem _ hp,e⟩
  test := by
    rintro _ ⟨p,_,rfl⟩ u _ hu v _ hv ne
    exact p.edges h.pos hb hu hv ne
  corners := by
    rintro _ ⟨p,hp,rfl⟩ _ ⟨q,hq,rfl⟩ ne w
    exact corner_agree (h.crossings p hp q hq (fun e => ne (congrArg _ e)))
      (h.left p hp) (h.left q hq) w

def BoxCertificates : Prop :=
  ∀ r ∈ rows, ∀ h : Good r, Nonempty (BandCover r (r.band h)) ∧
    ∀ b : ℝ, 0.87899 ≤ b → b < 1 → r.covers b → ProgressCheck b (r.band h)

theorem BoxCertificates.verified (d : BoxCertificates) : VerifiedBoxes := by
  intro r hr good b lo hi cut
  obtain ⟨⟨c⟩,p⟩ := d r hr good
  have hb : b ∈ Ioo (0:ℝ) 1 := ⟨lt_of_lt_of_le (by norm_num) lo,hi⟩
  exact ⟨⟨c.cover hb cut⟩,p b lo hi cut⟩

theorem BoxCertificates.events (d : BoxCertificates) : LocalEvents := d.verified.events

end
end AGlob.Basin.Peak.Comparison

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
theorem wide_of_boxes (d : Comparison.BoxCertificates) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_certificates d.verified
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Comparison.RationalChart.regular
#print axioms AGlob.Basin.Peak.Comparison.RationalChart.real
#print axioms AGlob.Basin.Peak.Comparison.RationalInput.regular
#print axioms AGlob.Basin.Peak.Comparison.RationalInput.real
#print axioms AGlob.Basin.Peak.Comparison.Itinerary.flight
#print axioms AGlob.Basin.Peak.Comparison.Itinerary.real
#print axioms AGlob.Basin.Peak.Comparison.CheckedRow.data
#print axioms AGlob.Basin.Peak.Comparison.CheckedRow.row
#print axioms AGlob.Basin.Peak.Comparison.weighted
#print axioms AGlob.Basin.Peak.Comparison.clock_cont
#print axioms AGlob.Basin.Peak.Comparison.rect_convex
#print axioms AGlob.Basin.Peak.Comparison.normalization
#print axioms AGlob.Basin.Peak.Comparison.coord_speed
#print axioms AGlob.Basin.Peak.Comparison.direction_bound
#print axioms AGlob.Basin.Peak.Comparison.sectionLine
#print axioms AGlob.Basin.Peak.Comparison.section_point
#print axioms AGlob.Basin.Peak.Comparison.substitute
#print axioms AGlob.Basin.Peak.Comparison.Slice.coords
#print axioms AGlob.Basin.Peak.Comparison.Slice.restrict
#print axioms AGlob.Basin.Peak.Comparison.Slice.output
#print axioms AGlob.Basin.Peak.Comparison.boxSlice
#print axioms AGlob.Basin.Peak.Comparison.Schedule.slice
#print axioms AGlob.Basin.Peak.Comparison.Stamps.slice
#print axioms AGlob.Basin.Peak.Comparison.Schedule.track
#print axioms AGlob.Basin.Peak.Comparison.normalized_input
#print axioms AGlob.Basin.Peak.Comparison.bound_identity
#print axioms AGlob.Basin.Peak.Comparison.axis_identity
#print axioms AGlob.Basin.Peak.Comparison.InteriorChecks.inside
#print axioms AGlob.Basin.Peak.Comparison.time_test
#print axioms AGlob.Basin.Peak.Comparison.ContractLeaf.time_ok
#print axioms AGlob.Basin.Peak.Comparison.ContractLeaf.point
#print axioms AGlob.Basin.Peak.Comparison.ContractLeaf.tile
#print axioms AGlob.Basin.Peak.Comparison.weighted_read
#print axioms AGlob.Basin.Peak.Comparison.ContractLeaf.side
#print axioms AGlob.Basin.Peak.Comparison.ContractLeaf.edges
#print axioms AGlob.Basin.Peak.Comparison.corner_agree
#print axioms AGlob.Basin.Peak.Comparison.BandCover.cover
#print axioms AGlob.Basin.Peak.Comparison.BoxCertificates.verified
#print axioms AGlob.Basin.Peak.Comparison.BoxCertificates.events
#print axioms AGlob.Basin.Peak.wide_of_boxes
```

### File `AASLocalTests`

```lean
/-
AAS, lower interval. The actual subdivision of the 115 jobs of desk #17917.
By @0thomas with Codex (GPT-6). The entries, boxes and underlying approach
come from @rdrd111, biology PR #590. The scalar integer interval lemmas
come from the proofs in PRs #502, #570 and #1127.

The kernel checks the 6,952 exclusions, the partition covering, the 14
intermediate assignments, and all 585 inner boxes for admissibility.
The remaining hypothesis AGlob.Basin.Peak.Exclusion.LocalCertificates
requests the local polynomial and arithmetic data on the 30,406 integrated
boxes. The numerical steps and their correspondence with the checker are
external. This theorem is a conditional reduction for the lower interval.
-/
import AASCoverTests

set_option format.width 180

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
end AGlob

/-! Integer version of the exclusions in check.py using the signed
interval arithmetic of the equilibrium proof at resolution 10^(-24). -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

def thousandths (a : ℤ) := IB.point (a * 1000000000000000000000)
def raw (a b : ℤ) : IB := ⟨a*1000000000000,b*1000000000000⟩
structure Cell where
  beta : IB
  amp : IB
  s : IB
  t : IB

def cell (a b c d e f g h : ℤ) : Cell := ⟨raw a b,raw c d,raw e f,raw g h⟩

def one := IB.num 1
def level := thousandths 125
def floorY := thousandths 90
def upperZ := thousandths 1400
def ic : ℕ → IB
  | 0 => igg.divPos (idd.add one)
  | n+1 =>
    let k := IB.num (n+1)
    ((ic n).mul (k.add ((igg.mul iff).divPos (iff.add k)))).divPos ((idd.add k).add one)
def ij (n : ℕ) := ((ic n).mul iff).divPos (iff.add (IB.num (n+1)))
def power (x : IB) : ℕ → IB
  | 0 => one
  | n+1 => (power x n).mul x
def expansion (c : ℕ → IB) (u : IB) : ℕ → IB
  | 0 => IB.num 0
  | n+1 => (expansion c u n).add ((c n).mul (power u (n+1)))

namespace Cell
variable (X : Cell)
def den := ((igg.mul imm).add ((igg.mul (one.add ikk)).mul X.beta)).add (X.beta.mul X.beta)
def v := (igg.sub (idd.mul X.beta)).divPos X.den
def q := X.beta.mul X.v
def h := (one.sub X.beta).mul X.v

def A := (X.q.sub floorY).mul X.amp
def Y := floorY.add ((X.q.sub floorY).mul (one.sub X.amp))
def Z := X.q.add (X.A.mul (X.s.sub one))
def L := X.Y.add X.h
def P := ((one.add ikk).add imm).add ((one.add (((idd.sub X.h).mul X.h).divPos
  (X.L.mul X.v))).divPos igg)
def U := ((idd.add X.Z).mul X.Y).divPos (igg.mul X.L)
def V := (X.s.mul ((one.sub (iee.divPos (idd.add X.Z))).add (X.Y.divPos (igg.mul X.L)))).add
  ((X.t.mul imm).mul X.L)
def minimum := ((X.V.sub X.P).mul (one.add (X.A.mul X.t))).add (X.t.mul (iff.sub X.U))

def excludeMin : Bool := decide (0 < X.den.l ∧ 0 < (X.L.mul X.v).l ∧ 0 < (igg.mul X.L).l ∧
  0 < (idd.add X.Z).l ∧ 0 < X.minimum.l)

def W := (level.add X.h).mul X.t
def cap := ((thousandths 355).mul floorY).divPos (floorY.add X.h)
def cross := ((X.amp.mul (X.s.sub level)).mul (one.sub X.cap)).sub
  ((X.cap.mul (upperZ.sub level)).mul (one.sub X.amp))
def uTest (i : ℕ) : Bool :=
  match i with
  | 0 => decide (X.W.h < X.h.l)
  | 1 => decide (((thousandths 1650).mul X.W).h < level.l)
  | 2 => decide (((igg.mul X.amp).mul X.W).h < ((idd.add X.s).mul level).l)
  | 3 => decide (X.s.h < ((iee.divPos iff).mul (X.W.sub X.h)).l)
  | 4 => decide (X.s.h < (((thousandths 310).mul (X.W.sub X.h)).sub ((thousandths 1750).mul X.h)).l)
  | 5 => decide (level.h < X.s.l ∧ 0 < (floorY.add X.h).l ∧ 0 < X.cross.l)
  | 6 => decide (level.h < X.s.l ∧ 0 < (floorY.add X.h).l ∧
      X.cap.h < X.amp.l ∧ one.h < (X.amp.add X.s).l)
  | 7 => decide (level.h < (X.h.mul (expansion ic X.amp 13)).l)
  | _ => decide (X.W.h < (X.h.mul (one.add (expansion ij X.amp 12))).l)
def excludeUp (i : ℕ) : Bool := decide (0 < X.den.l) && X.uTest i
end Cell

end AGlob.Basin.Peak.Exclusion

/-! Interval certificates for the parameters and both polynomial
constraints at the upward crossing. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

theorem ordered {p q : IB} {x y : ℝ} (a : p.holds x) (b : q.holds y) (lt : p.h < q.l) :
    x < y := by
  have t : (p.h:ℝ) < q.l := by exact_mod_cast lt
  exact lt_of_mul_lt_mul_right (a.2.trans_lt (t.trans_le b.1)) ib_zero.le

theorem h1 : one.holds 1 := by simpa [one] using IB.holds.num 1
theorem h0 : (IB.num 0).holds 0 := by simpa using IB.holds.num 0
theorem hY : level.holds (1/8) := by norm_num [level,thousandths,IB.holds,IB.point,baseS]
theorem hF : floorY.holds 0.09 := by norm_num [floorY,thousandths,IB.holds,IB.point,baseS]
theorem hZ : upperZ.holds 1.4 := by norm_num [upperZ,thousandths,IB.holds,IB.point,baseS]
theorem h165 : (thousandths 1650).holds 1.65 := by norm_num [thousandths,IB.holds,IB.point,baseS]
theorem h31 : (thousandths 310).holds 0.31 := by norm_num [thousandths,IB.holds,IB.point,baseS]
theorem h175 : (thousandths 1750).holds 1.75 := by norm_num [thousandths,IB.holds,IB.point,baseS]
theorem h355 : (thousandths 355).holds 0.355 := by norm_num [thousandths,IB.holds,IB.point,baseS]

theorem hn (n : ℕ) : (IB.num (n+1)).holds (n+1:ℝ) := by
  simpa using IB.holds.num ((n:ℤ)+1)

theorem hf (n : ℕ) : 0 < (iff.add (IB.num (n+1))).l := by
  have b : 0 < iff.l := by decide
  exact add_pos b (mul_pos (by omega) (by decide : (0:ℤ) < baseS))

theorem hd (n : ℕ) : 0 < ((idd.add (IB.num (n+1))).add one).l := by
  have b : 0 < idd.l := by decide
  exact add_pos (add_pos b (mul_pos (by omega) (by decide : (0:ℤ) < baseS))) (by decide : 0 < one.l)

theorem hc (n : ℕ) : (ic n).holds (coeff n) := by
  induction n with
  | zero => exact gg_ib.divPos (dd_ib.add h1) (by decide)
  | succ n ih =>
    exact (ih.mul ((hn n).add ((gg_ib.mul ff_ib).divPos (ff_ib.add (hn n)) (hf n)))).divPos
      ((dd_ib.add (hn n)).add h1) (hd n)

theorem hj (n : ℕ) : (ij n).holds (jc n) :=
  ((hc n).mul ff_ib).divPos (ff_ib.add (hn n)) (hf n)

theorem hpowers {x : IB} {u : ℝ} (v : x.holds u) (n : ℕ) : (power x n).holds (u^n) := by
  induction n with
  | zero => rw [pow_zero];exact h1
  | succ n ih => rw [pow_succ];exact ih.mul v

theorem series {x : IB} {u : ℝ} {a : ℕ → IB} {f : ℕ → ℝ}
    (h : ∀ i, (a i).holds (f i)) (v : x.holds u) (n : ℕ) :
    (expansion a x n).holds (poly f u n) := by
  induction n with
  | zero => exact h0
  | succ n ih => exact ih.add ((h n).mul (hpowers v (n+1)))

namespace Cell
variable {X : Cell} {b : ℝ}
theorem denominator (hb : X.beta.holds b) : X.den.holds (lw b) :=
  ((gg_ib.mul mm_ib).add ((gg_ib.mul (h1.add kk_ib)).mul hb)).add (hb.mul hb)

theorem v_bound (hb : X.beta.holds b) (bp : 0 < b) (p : 0 < X.den.l) :
    X.v.holds (qw b/b) := by
  have e : qw b/b = (gg-dd*b)/lw b := by
    rw [qw,mul_div_assoc,mul_div_cancel_left₀ _ bp.ne']
  rw [e]
  exact (gg_ib.sub (dd_ib.mul hb)).divPos (denominator hb) p

theorem q_bound (hb : X.beta.holds b) (bp : 0 < b) (p : 0 < X.den.l) :
    X.q.holds (qw b) := by
  simpa only [q,mul_div_cancel₀ _ bp.ne'] using hb.mul (v_bound hb bp p)

theorem h_bound (hb : X.beta.holds b) (bp : 0 < b) (p : 0 < X.den.l) :
    X.h.holds (shiftQ b) := (h1.sub hb).mul (v_bound hb bp p)

end Cell

end AGlob.Basin.Peak.Exclusion

/-! Excluding a minimum box by a strictly positive lower endpoint for
the necessary nonpositive expression. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

def Cell.has (X : Cell) (b r s t : ℝ) :=
  X.beta.holds b ∧ X.amp.holds r ∧ X.s.holds s ∧ X.t.holds t

def MinCase (b r s t : ℝ) :=
  let A := (qw b-0.09)*r
  testMin (qw b-A) (qw b+A*(s-1)) (shiftQ b) A s t ≤ 0

def UpCase (b r s t : ℝ) :=
  let h := shiftQ b
  let W := (1/8+h)*t
  h ≤ W ∧ 1/8 ≤ 1.65*W ∧ (dd+s)*(1/8) ≤ gg*r*W ∧
  (ee/ff)*(W-h) ≤ s ∧ 0.31*(W-h)-1.75*h ≤ s ∧
  (s ≤ 1/8 ∨ (r*(s-1/8)*(1-initialCap b) ≤ initialCap b*(1.4-1/8)*(1-r) ∧
    (r ≤ initialCap b ∨ r+s ≤ 1))) ∧ h*poly coeff r 13 ≤ 1/8 ∧
  h*(1+poly jc r 12) ≤ W

namespace Cell
variable {X : Cell} {b r s t : ℝ}

theorem exclude_min (bp : 0 < b) (v : X.has b r s t) (ok : X.excludeMin = true) :
    ¬MinCase b r s t := by
  simp only [excludeMin,decide_eq_true_eq] at ok
  obtain ⟨den,lv,gl,dz,pass⟩ := ok
  obtain ⟨hb,hr,hs,ht⟩ := v
  have ig := q_bound hb bp den
  have ih := h_bound hb bp den
  let K := (qw b-0.09)*r
  have ha : X.A.holds K := (ig.sub hF).mul hr
  have hy : X.Y.holds (qw b-K) := by
    have eq : qw b-K = 0.09+(qw b-0.09)*(1-r) := by unfold K;ring
    rw [eq]
    exact hF.add ((ig.sub hF).mul (h1.sub hr))
  have hz : X.Z.holds (qw b+K*(s-1)) := ig.add (ha.mul (hs.sub h1))
  have hl : X.L.holds (qw b-K+shiftQ b) := hy.add ih
  have hv : X.v.holds (qw b-K+shiftQ b+K) := by
    have eq : qw b-K+shiftQ b+K = qw b/b := by
      unfold shiftQ
      have e := mul_div_cancel₀ (qw b) bp.ne'
      linear_combination -e
    rw [eq]
    exact v_bound hb bp den
  have p := ((h1.add kk_ib).add mm_ib).add ((h1.add (((dd_ib.sub ih).mul ih).divPos
    (hl.mul hv) lv)).divPos gg_ib (by decide))
  have u := ((dd_ib.add hz).mul hy).divPos (gg_ib.mul hl) gl
  have cost := (hs.mul ((h1.sub (ee_ib.divPos (dd_ib.add hz) dz)).add (hy.divPos
    (gg_ib.mul hl) gl))).add ((ht.mul mm_ib).mul hl)
  exact not_le.mpr ((((cost.sub p).mul (h1.add (ha.mul ht))).add
    (ht.mul (ff_ib.sub u))).pos pass)

end Cell

end AGlob.Basin.Peak.Exclusion

/-! The nine alternative upward tests. A smaller cell can fail any one of
the necessary conditions. It then contains no admissible upward crossing. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

namespace Cell
variable {X : Cell} {b r s t : ℝ}

theorem exclude_up (bp : 0 < b) (v : X.has b r s t) (i : ℕ) (ok : X.excludeUp i = true) :
    ¬UpCase b r s t := by
  simp only [excludeUp,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨den,pass⟩ := ok
  obtain ⟨hb,hr,hs,ht⟩ := v
  have ih := h_bound hb bp den
  have iw : X.W.holds ((1/8+shiftQ b)*t) := (hY.add ih).mul ht
  have capOK (p : 0 < (floorY.add X.h).l) : X.cap.holds (initialCap b) :=
    (h355.mul hF).divPos (hF.add ih) p
  rintro ⟨a,b1,c,d,e,g,i1,i2⟩
  unfold uTest at pass
  split at pass <;> simp only [decide_eq_true_eq] at pass
  · exact a.not_gt (ordered iw ih pass)
  · exact b1.not_gt (ordered (h165.mul iw) hY pass)
  · exact c.not_gt (ordered ((gg_ib.mul hr).mul iw) ((dd_ib.add hs).mul hY) pass)
  · exact d.not_gt (ordered hs ((ee_ib.divPos ff_ib (by decide)).mul (iw.sub ih)) pass)
  · exact e.not_gt (ordered hs ((h31.mul (iw.sub ih)).sub (h175.mul ih)) pass)
  · obtain ⟨sp,pos,large⟩ := pass
    have cap := capOK pos
    have upper := (g.resolve_left (ordered hY hs sp).not_ge).1
    have exp := ((hr.mul (hs.sub hY)).mul (h1.sub cap)).sub
      ((cap.mul (hZ.sub hY)).mul (h1.sub hr))
    exact (sub_nonpos.mpr upper).not_gt (exp.pos large)
  · obtain ⟨sp,pos,low,high⟩ := pass
    have bound := (g.resolve_left (ordered hY hs sp).not_ge).2
    exact bound.elim (ordered (capOK pos) hr low).not_ge (ordered h1 (hr.add hs) high).not_ge
  · exact i1.not_gt (ordered hY (ih.mul (series hc hr 13)) pass)
  · exact i2.not_gt (ordered iw (ih.mul (h1.add (series hj hr 12))) pass)

end Cell

def admissible (trough : Bool) (b r s t : ℝ) :=
  if trough then MinCase b r s t else UpCase b r s t
def test (trough : Bool) (k : ℕ) (X : Cell) :=
  if trough then X.excludeMin else X.excludeUp k

theorem excluded {b r s t : ℝ} {trough : Bool} {k : ℕ} {X : Cell}
    (bp : 0 < b) (v : X.has b r s t) (ok : test trough k X = true) :
    ¬admissible trough b r s t := by
  cases trough
  · exact Cell.exclude_up bp v k ok
  · exact Cell.exclude_min bp v ok

end AGlob.Basin.Peak.Exclusion

/-! A kernel-checked bisection tree. A split can never lose an input.
Only a certified exclusion may remove a leaf from the flow calculation. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

def mid (x : IB) := (x.l+x.h)/2000000000000*1000000000000
def lower (x : IB) (v : ℤ) : IB := ⟨x.l,v⟩
def upper (x : IB) (v : ℤ) : IB := ⟨v,x.h⟩

theorem cover {p : IB} {x : ℝ} (h : p.holds x) (v : ℤ) :
    (lower p v).holds x ∨ (upper p v).holds x := by
  rcases le_total (x*baseS) (v:ℝ) with l|u
  · exact .inl ⟨h.1,l⟩
  · exact .inr ⟨u,h.2⟩

inductive Axis where
  | beta | amp | s | t | cut (n : ℕ)

def pair (X : Cell) (v : ℤ) : Cell × Cell :=
  ({X with amp:=lower X.amp v},{X with amp:=upper X.amp v})

def fork (X : Cell) : Axis → Cell × Cell
  | .beta => ({X with beta:=lower X.beta (mid X.beta)},{X with beta:=upper X.beta (mid X.beta)})
  | .amp => pair X (mid X.amp)
  | .s => ({X with s:=lower X.s (mid X.s)},{X with s:=upper X.s (mid X.s)})
  | .t => ({X with t:=lower X.t (mid X.t)},{X with t:=upper X.t (mid X.t)})
  | .cut n => pair X (n*100000000000000000000000)

variable {b r s t : ℝ} {X : Cell}
theorem children (h : X.has b r s t) (i : Axis) :
    (fork X i).1.has b r s t ∨ (fork X i).2.has b r s t := by
  obtain ⟨hb,hr,hs,ht⟩ := h
  have amp (v : ℤ) : (pair X v).1.has b r s t ∨ (pair X v).2.has b r s t :=
    (cover hr v).imp (fun a => ⟨hb,a,hs,ht⟩) (fun a => ⟨hb,a,hs,ht⟩)
  cases i with
  | beta => exact (cover hb (mid X.beta)).imp (fun a => ⟨a,hr,hs,ht⟩) (fun a => ⟨a,hr,hs,ht⟩)
  | amp => exact amp _
  | s => exact (cover hs (mid X.s)).imp (fun a => ⟨hb,hr,a,ht⟩) (fun a => ⟨hb,hr,a,ht⟩)
  | t => exact (cover ht (mid X.t)).imp (fun a => ⟨hb,hr,hs,a⟩) (fun a => ⟨hb,hr,hs,a⟩)
  | cut _ => exact amp _

inductive Tree where
  | flow
  | skip (test : ℕ)
  | split (axis : Axis) (l r : Tree)

namespace Tree
def checks (trough : Bool) : Tree → Cell → Bool
  | .flow, _ => true
  | .skip k, x => test trough k x
  | .split i l r, x => checks trough l (fork x i).1 && checks trough r (fork x i).2

def includes (u : Cell) : Tree → Cell → Prop
  | .flow, x => u = x
  | .skip _, _ => False
  | .split i l r, x => includes u l (fork x i).1 ∨ includes u r (fork x i).2

def count (flow : Bool) : Tree → ℕ
  | .flow => if flow then 1 else 0
  | .skip _ => if flow then 0 else 1
  | .split _ l r => count flow l + count flow r

theorem sound {trough : Bool} (T : Tree) (bp : 0 < b) (v : X.has b r s t)
    (a : admissible trough b r s t) (ok : checks trough T X = true) :
    ∃ u, includes u T X ∧ u.has b r s t := by
  induction T generalizing X with
  | flow => exact ⟨X,rfl,v⟩
  | skip k => exact False.elim (excluded bp v (k:=k) ok a)
  | split i l q left right =>
    rw [checks,Bool.and_eq_true] at ok
    rcases children v i with hl|hr
    · obtain ⟨u,h,w⟩ := left hl ok.1
      exact ⟨u,Or.inl h,w⟩
    · obtain ⟨u,h,w⟩ := right hr ok.2
      exact ⟨u,Or.inr h,w⟩

theorem branch {trough : Bool} {i : Axis} {l r : Tree}
    (a : checks trough l (fork X i).1 = true) (b : checks trough r (fork X i).2 = true) :
    checks trough (.split i l r) X = true := by
  rw [checks,a,b];rfl

end Tree

end AGlob.Basin.Peak.Exclusion

/-! The coordinates and necessary tests in the tree are those obtained
from actual minimum and upward-crossing points of the limiting trajectories. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

def AtMin (b : ℝ) (x : Pt) (r s t : ℝ) :=
  let A := (qw b-0.09)*r
  0 < A ∧ qw b*x 1 = qw b-A ∧ qw b*x 2 = qw b+A*(s-1) ∧
  physW b x = (qw b*x 1+shiftQ b)*(1+A*t) ∧
  gg*Uc b x*physW b x = (dd+qw b*x 2)*(qw b*x 1)

def AtUp (b : ℝ) (x : Pt) (r s t : ℝ) :=
  Uc b x = r ∧ qw b*x 1 = 1/8 ∧ qw b*x 2 = s ∧ physW b x = (1/8+shiftQ b)*t

variable {b : ℝ} {x : Pt}

theorem minimum_values (bp : 0 < b) (bu : b < 1) (p : TroughPoint b x) :
    ∃ r ∈ Icc (0:ℝ) 1, ∃ s ∈ Icc (0:ℝ) 2.4, ∃ t ∈ Icc (0:ℝ) 0.3,
      AtMin b x r s t ∧ MinCase b r s t := by
  obtain ⟨floor,lt,_,_,_,r,hr,s,hs,t,ht,h1,h2,h3,h4,test⟩ := p
  have pos : 0 < (qw b-0.09)*r := by
    have e := mul_lt_of_lt_one_right (qw_pos bp bu.le) lt
    exact mul_pos (sub_pos.mpr (floor.trans e)) hr.1
  refine ⟨r,Ioo_subset_Icc_self hr,s,Ico_subset_Icc_self hs,t,Ico_subset_Icc_self ht,
    ⟨pos,h1,h2,h3,h4⟩,?_⟩
  rw [h1,h2] at test
  exact test

theorem upward_values (p : UpPoint b x) :
    ∃ r ∈ Icc (0.1:ℝ) 1, ∃ s ∈ Icc (0:ℝ) 1.4, ∃ t ∈ Icc (0.33:ℝ) 1,
      AtUp b x r s t ∧ UpCase b r s t := by
  obtain ⟨t,ht,eq,hu,hs,w,a,b1,c,d,e,g,i,j⟩ := p
  rw [w] at a b1 c d e j
  exact ⟨_,hu,_,hs,t,ht,⟨rfl,eq,rfl,w⟩,a,b1,c,d,e,g,i,j⟩

theorem raw_inside {x : ℝ} {lo hi : ℤ} (h : x ∈ Icc ((lo:ℝ)/10^12) ((hi:ℝ)/10^12)) :
    (raw lo hi).holds x := by
  simp only [IB.holds,raw,Int.cast_mul,baseS]
  norm_num at h ⊢
  constructor <;> linarith only [h.1,h.2]

end AGlob.Basin.Peak.Exclusion

/-! Full midpoint plans for the two entry families. F is a box for the
flow checker. Xn is an exclusion by test n. The S nodes split the four axes.
A pair of successive tenths is joined at its explicit shared boundary. -/
namespace AGlob.Basin.Peak.Exclusion.Plans
set_option maxHeartbeats 320000000
set_option maxRecDepth 8192
def F := Tree.flow
def X0 := Tree.skip 0
def X1 := Tree.skip 1
def X2 := Tree.skip 2
def X3 := Tree.skip 3
def X4 := Tree.skip 4
def X5 := Tree.skip 5
def X6 := Tree.skip 6
def X7 := Tree.skip 7
def X8 := Tree.skip 8
def X9 := Tree.skip 9
def S0 := Tree.split .beta
def S1 := Tree.split .amp
def S2 := Tree.split .s
def S3 := Tree.split .t

def t3_0 : Tree := @TREE:t3_0@
theorem t3_0_checks : Tree.checks true t3_0 (cell 878990000000 1000000000000 0 100000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_1 : Tree := @TREE:t3_1@
theorem t3_1_checks : Tree.checks true t3_1 (cell 878990000000 1000000000000 100000000000 200000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_2 : Tree := @TREE:t3_2@
theorem t3_2_checks : Tree.checks true t3_2 (cell 878990000000 1000000000000 200000000000 300000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_3 : Tree := @TREE:t3_3@
theorem t3_3_checks : Tree.checks true t3_3 (cell 878990000000 1000000000000 300000000000 400000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_4 : Tree := @TREE:t3_4@
theorem t3_4_checks : Tree.checks true t3_4 (cell 878990000000 1000000000000 400000000000 500000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_5 : Tree := @TREE:t3_5@
theorem t3_5_checks : Tree.checks true t3_5 (cell 878990000000 1000000000000 500000000000 600000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_6 : Tree := @TREE:t3_6@
theorem t3_6_checks : Tree.checks true t3_6 (cell 878990000000 1000000000000 600000000000 700000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_7 : Tree := @TREE:t3_7@
theorem t3_7_checks : Tree.checks true t3_7 (cell 878990000000 1000000000000 700000000000 800000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_8 : Tree := @TREE:t3_8@
theorem t3_8_checks : Tree.checks true t3_8 (cell 878990000000 1000000000000 800000000000 900000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def t3_9 : Tree := @TREE:t3_9@
theorem t3_9_checks : Tree.checks true t3_9 (cell 878990000000 1000000000000 900000000000 1000000000000 0 2400000000000 0 300000000000) = true := by
  decide +kernel

def troughRoot : Cell := cell 878990000000 1000000000000 0 1000000000000 0 2400000000000 0 300000000000
def trough : Tree := (.split (.cut 1) t3_0 (.split (.cut 2) t3_1 (.split (.cut 3) t3_2 (.split (.cut 4) t3_3 (.split (.cut 5) t3_4 (.split (.cut 6) t3_5 (.split (.cut 7) t3_6 (.split (.cut 8) t3_7 (.split (.cut 9) t3_8 t3_9)))))))))
theorem trough_checks : Tree.checks true trough troughRoot = true := by
  unfold trough
  apply Tree.branch
  · exact t3_0_checks
  apply Tree.branch
  · exact t3_1_checks
  apply Tree.branch
  · exact t3_2_checks
  apply Tree.branch
  · exact t3_3_checks
  apply Tree.branch
  · exact t3_4_checks
  apply Tree.branch
  · exact t3_5_checks
  apply Tree.branch
  · exact t3_6_checks
  apply Tree.branch
  · exact t3_7_checks
  apply Tree.branch
  · exact t3_8_checks
  exact t3_9_checks
theorem trough_size : Tree.count true trough = 4969 ∧ Tree.count false trough = 1073 := by
  decide +kernel

def t4_1 : Tree := @TREE:t4_1@
theorem t4_1_checks : Tree.checks false t4_1 (cell 878990000000 1000000000000 100000000000 200000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_2 : Tree := @TREE:t4_2@
theorem t4_2_checks : Tree.checks false t4_2 (cell 878990000000 1000000000000 200000000000 300000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_3 : Tree := @TREE:t4_3@
theorem t4_3_checks : Tree.checks false t4_3 (cell 878990000000 1000000000000 300000000000 400000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_4 : Tree := @TREE:t4_4@
theorem t4_4_checks : Tree.checks false t4_4 (cell 878990000000 1000000000000 400000000000 500000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_5 : Tree := @TREE:t4_5@
theorem t4_5_checks : Tree.checks false t4_5 (cell 878990000000 1000000000000 500000000000 600000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_6 : Tree := @TREE:t4_6@
theorem t4_6_checks : Tree.checks false t4_6 (cell 878990000000 1000000000000 600000000000 700000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_7 : Tree := @TREE:t4_7@
theorem t4_7_checks : Tree.checks false t4_7 (cell 878990000000 1000000000000 700000000000 800000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_8 : Tree := @TREE:t4_8@
theorem t4_8_checks : Tree.checks false t4_8 (cell 878990000000 1000000000000 800000000000 900000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def t4_9 : Tree := @TREE:t4_9@
theorem t4_9_checks : Tree.checks false t4_9 (cell 878990000000 1000000000000 900000000000 1000000000000 0 1400000000000 330000000000 1000000000000) = true := by
  decide +kernel

def upwardRoot : Cell := cell 878990000000 1000000000000 100000000000 1000000000000 0 1400000000000 330000000000 1000000000000
def upward : Tree := (.split (.cut 2) t4_1 (.split (.cut 3) t4_2 (.split (.cut 4) t4_3 (.split (.cut 5) t4_4 (.split (.cut 6) t4_5 (.split (.cut 7) t4_6 (.split (.cut 8) t4_7 (.split (.cut 9) t4_8 t4_9))))))))
theorem upward_checks : Tree.checks false upward upwardRoot = true := by
  unfold upward
  apply Tree.branch
  · exact t4_1_checks
  apply Tree.branch
  · exact t4_2_checks
  apply Tree.branch
  · exact t4_3_checks
  apply Tree.branch
  · exact t4_4_checks
  apply Tree.branch
  · exact t4_5_checks
  apply Tree.branch
  · exact t4_6_checks
  apply Tree.branch
  · exact t4_7_checks
  apply Tree.branch
  · exact t4_8_checks
  exact t4_9_checks
theorem upward_size : Tree.count true upward = 11791 ∧ Tree.count false upward = 5879 := by
  decide +kernel
end AGlob.Basin.Peak.Exclusion.Plans

/-! Unconditional coverage of every possible minimum and upward crossing
by the integration leaves of groups 3 and 4. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Plans
variable {b : ℝ} {x : Pt}

theorem minimum_cell (lo : 0.87899 ≤ b) (hi : b < 1) (p : TroughPoint b x) :
    ∃ C, Tree.includes C trough troughRoot ∧
      ∃ r s t, C.has b r s t ∧ AtMin b x r s t := by
  have bp : 0 < b := lt_of_lt_of_le (by norm_num) lo
  obtain ⟨r,hr,s,hs,t,ht,val,legal⟩ := minimum_values bp hi p
  have h : troughRoot.has b r s t := by
    unfold troughRoot cell Cell.has
    refine ⟨raw_inside ?_,raw_inside ?_,raw_inside ?_,raw_inside ?_⟩
    · norm_num [mem_Icc] at lo hi ⊢
      constructor <;> linarith
    · norm_num [mem_Icc] at hr ⊢
      exact hr
    · norm_num [mem_Icc] at hs ⊢
      exact hs
    · norm_num [mem_Icc] at ht ⊢
      exact ht
  obtain ⟨C,hc,e⟩ := trough.sound bp h (trough:=true) legal trough_checks
  exact ⟨C,hc,r,s,t,e,val⟩

theorem upward_cell (lo : 0.87899 ≤ b) (hi : b < 1) (p : UpPoint b x) :
    ∃ C, Tree.includes C upward upwardRoot ∧
      ∃ r s t, C.has b r s t ∧ AtUp b x r s t := by
  have bp : 0 < b := lt_of_lt_of_le (by norm_num) lo
  obtain ⟨r,hr,s,hs,t,ht,val,legal⟩ := upward_values p
  have h : upwardRoot.has b r s t := by
    unfold upwardRoot cell Cell.has
    refine ⟨raw_inside ?_,raw_inside ?_,raw_inside ?_,raw_inside ?_⟩
    · norm_num [mem_Icc] at lo hi ⊢
      constructor <;> linarith
    · norm_num [mem_Icc] at hr ⊢
      exact hr
    · norm_num [mem_Icc] at hs ⊢
      exact hs
    · norm_num [mem_Icc] at ht ⊢
      exact ht
  obtain ⟨C,hc,e⟩ := upward.sound bp h (trough:=false) legal upward_checks
  exact ⟨C,hc,r,s,t,e,val⟩

end AGlob.Basin.Peak.Exclusion

/-! The numerical inequalities for the other four groups. Each real
output is only required to belong to its validated model. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
open Comparison
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

noncomputable section
def low (P : Grid.Model) := Grid.value (P.enclosure.c-P.enclosure.r)
def high (P : Grid.Model) := Grid.value (P.enclosure.c+P.enclosure.r)
def range (P : Grid.Model) := Icc (low P) (high P)

theorem in_range {P : Grid.Model} {x : ℝ} {w : Grid.Input} (hw : ∀ i, ‖w i‖ ≤ 1)
    (h : Grid.Encloses P w x) : x ∈ range P := by
  have e := Grid.Model.Holds.disc h (Grid.basis_unit hw) (Grid.base_weight _)
  rw [Grid.Disc.Holds,Grid.Disc.center,Grid.complex_dist] at e
  obtain ⟨l,u⟩ := abs_le.mp e
  simp only [range,mem_Icc,low,high,Grid.value_sub,Grid.value_add]
  constructor <;> linarith only [l,u]

structure Output where
  a : Grid.Model
  s : Grid.Model
  t : Grid.Model
  ratio : Grid.Model

namespace Output
variable (P : Output)

def Holds (w : CVec) (u : Coord) (r : ℝ) :=
  Grid.Encloses P.a w u.1 ∧ Grid.Encloses P.s w u.2.1 ∧
  Grid.Encloses P.t w u.2.2 ∧ Grid.Encloses P.ratio w ((u.1/r : ℝ):ℂ)

def Contains (u : Coord) (r : ℝ) := u.1 ∈ range P.a ∧ u.2.1 ∈ range P.s ∧
  u.2.2 ∈ range P.t ∧ u.1/r ∈ range P.ratio

def sides (s t : ℝ) := -s < low P.s ∧ high P.s < s ∧ -t < low P.t ∧ high P.t < t

def positive := 0 < low P.a ∨ 0 < low P.ratio
def wide (D : Band) := P.positive ∧ high P.a < 7.25 ∧ P.sides D.ds D.dt
def growing (D : Band) := P.wide D ∧ 1.00000005 < low P.ratio ∧ high P.a < D.h
def falling (D : Band) := P.wide D ∧ D.l < low P.a ∧ high P.ratio < 0.99999995

def enters (b : ℝ) := P.positive ∧ (
    (0.87899 ≤ b ∧ high P.a < 2.2 ∧ P.sides 0.020 0.007) ∨
    (0.904 ≤ b ∧ high P.a < 3.4 ∧ P.sides 0.018 0.005) ∨
    (0.946 ≤ b ∧ high P.a < 4.6 ∧ P.sides 0.012 0.003) ∨
    (0.980 ≤ b ∧ high P.a < 5.75 ∧ P.sides 0.007 0.0015) ∨
    (0.995 ≤ b ∧ high P.a < 7.25 ∧ P.sides 0.0025 0.0008))

variable {P : Output} {w : CVec} {u : Coord} {r : ℝ} {D : Band}

theorem Holds.contains (h : P.Holds w u r) (hw : ∀ i, ‖w i‖ ≤ 1) : P.Contains u r :=
  ⟨in_range hw h.1,in_range hw h.2.1,in_range hw h.2.2.1,in_range hw h.2.2.2⟩

namespace Contains
variable (v : P.Contains u r)
include v

theorem pos (h : P.positive) (hr : 0 < r) : 0 < u.1 := by
  rcases h with l|l
  · exact l.trans_le v.1.1
  · simpa only [zero_mul] using (lt_div_iff₀ hr).mp (l.trans_le v.2.2.2.1)

theorem offsets {s t : ℝ} (h : P.sides s t) : u.2 ∈ offset s t :=
  ⟨⟨h.1.le.trans v.2.1.1,v.2.1.2.trans h.2.1.le⟩,
   ⟨h.2.2.1.le.trans v.2.2.1.1,v.2.2.1.2.trans h.2.2.2.le⟩⟩

theorem inside (h : P.wide D) (hr : 0 < r) : u ∈ D.wide :=
  ⟨⟨v.pos h.1 hr,v.1.2.trans h.2.1.le⟩,v.offsets h.2.2⟩

theorem low_case (h : P.growing D) (hr : 0 < r) :
    u ∈ D.wide ∧ 1.00000005 < u.1/r ∧ u.1 < D.h :=
  ⟨v.inside h.1 hr,h.2.1.trans_le v.2.2.2.1,v.1.2.trans_lt h.2.2⟩

theorem high_case (h : P.falling D) (hr : 0 < r) :
    u ∈ D.wide ∧ D.l < u.1 ∧ u.1/r < 0.99999995 :=
  ⟨v.inside h.1 hr,h.2.1.trans_le v.1.1,v.2.2.2.2.trans_lt h.2.2⟩
end Contains
end Output
end

end AGlob.Basin.Peak.Exclusion

/-! Output checks for the five entry rectangles. A small amplitude
may use any of the tighter offset bounds. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

theorem offset_mono {s t x y : ℝ} (a : s ≤ x) (b : t ≤ y) :
    offset s t ⊆ offset x y := by
  intro u h
  exact ⟨Icc_subset_Icc (neg_le_neg a) a h.1,Icc_subset_Icc (neg_le_neg b) b h.2⟩

namespace Output.Contains
variable {b r : ℝ} {P : Output} {u : Coord} (h : P.Contains u r)
include h
theorem entry_of_bounds (hr : 0 < r) (g : P.enters b) : u ∈ entry b := by
  have pos := h.pos g.1 hr
  have e1 (a : 0.87899 ≤ b) (d : u.1 ≤ 2.2) (z : u.2 ∈ offset 0.020 0.007) :
      u ∈ entry b := Or.inl ⟨a,⟨pos,d⟩,z⟩
  have e2 (a : 0.904 ≤ b) (d : u.1 ≤ 3.4) (z : u.2 ∈ offset 0.018 0.005) :
      u ∈ entry b := by
    rcases le_total 2.2 u.1 with f|f
    · exact Or.inr (Or.inl ⟨a,⟨f,d⟩,z⟩)
    · exact e1 (le_trans (by norm_num) a) f (offset_mono (by norm_num) (by norm_num) z)
  have e3 (a : 0.946 ≤ b) (d : u.1 ≤ 4.6) (z : u.2 ∈ offset 0.012 0.003) :
      u ∈ entry b := by
    rcases le_total 3.4 u.1 with f|f
    · exact Or.inr (Or.inr (Or.inl ⟨a,⟨f,d⟩,z⟩))
    · exact e2 (le_trans (by norm_num) a) f (offset_mono (by norm_num) (by norm_num) z)
  have e4 (a : 0.980 ≤ b) (d : u.1 ≤ 5.75) (z : u.2 ∈ offset 0.007 0.0015) :
      u ∈ entry b := by
    rcases le_total 4.6 u.1 with f|f
    · exact Or.inr (Or.inr (Or.inr (Or.inl ⟨a,⟨f,d⟩,z⟩)))
    · exact e3 (le_trans (by norm_num) a) f (offset_mono (by norm_num) (by norm_num) z)
  have e5 (a : 0.995 ≤ b) (d : u.1 ≤ 7.25) (z : u.2 ∈ offset 0.0025 0.0008) :
      u ∈ entry b := by
    rcases le_total 5.75 u.1 with f|f
    · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨a,⟨f,d⟩,z⟩)))
    · exact e4 (le_trans (by norm_num) a) f (offset_mono (by norm_num) (by norm_num) z)
  rcases g.2 with z|z|z|z|z
  · exact e1 z.1 (h.1.2.trans z.2.1.le) (h.offsets z.2.2)
  · exact e2 z.1 (h.1.2.trans z.2.1.le) (h.offsets z.2.2)
  · exact e3 z.1 (h.1.2.trans z.2.1.le) (h.offsets z.2.2)
  · exact e4 z.1 (h.1.2.trans z.2.1.le) (h.offsets z.2.2)
  · exact e5 z.1 (h.1.2.trans z.2.1.le) (h.offsets z.2.2)
end Output.Contains

end AGlob.Basin.Peak.Exclusion

/-! One record of inequalities per retained progress or entry leaf.
The normalized parameter follows a common schedule of polynomial steps. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Comparison Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

structure Travel where
  T : Grid.Model
  P : Output
  m : ℝ
  M : ℝ
  a : ℝ
  r : ℝ
  c : CVec → Comparison.Chart
  x : CVec → CVec
  A : CVec → Set CVec
  B : CVec → Set CVec
  steps : List (CVec → ℂ)
  w : Vec
  k : Vec
  time : 0 < low T
  radius : r = Grid.value T.r
  pos : 0 < r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  init : ∀ z ∈ polydisc, x z ∈ A z
  path : Schedule c A steps B
  tube : ∀ z ∈ polydisc, ∀ v ∈ B z, TimeTube (c z) v r M w k
  value : ∀ z ∈ polydisc, ∀ v ∈ B z, ‖(c z).field v 1‖ ≤ a
  center : ∀ z ∈ polydisc, ∀ v ∈ B z, ((c z).accel v 1).re ≤ -m

namespace Travel
variable (q : Travel) (b : ℝ) (y : State) (σ : ℝ)

def represents := ∃ (z : CVec) (u : Units) (p : ℝ),
  z ∈ polydisc ∧ q.c z = u.chart b ∧ q.x z = u.coord b y ∧
  Stamps z q.steps p ∧ |p-Grid.value q.T.enclosure.c| ≤ Grid.value (q.T.enclosure.r-q.T.r) ∧
  ∀ v ∈ q.B z, ∀ a : State, (∀ j, ‖u.coord b a j-v j‖ ≤ q.r*q.w j) →
    q.P.Holds z (read b a) σ

variable {q b y σ} {S : Set Coord}
theorem represents.direct (h : q.represents b y σ) (into : ∀ a, q.P.Contains a σ → a ∈ S) :
    Direct b y S := by
  obtain ⟨z,u,p,hz,cfg,init,time,early,image⟩ := h
  have st : u.coord b y ∈ q.A z := init ▸ q.init _ hz
  have path : RealTrack (u.chart b) (q.A z) p (q.B z) := cfg ▸ q.path.track hz time
  have tu := q.tube z hz
  have neg := q.center z hz
  have small := q.value z hz
  rw [cfg] at tu neg small
  have past : 0 < p-q.r := by
    have e := q.time
    rw [low,Grid.value_sub] at e
    rw [Grid.value_sub] at early
    linarith only [q.radius,e,(abs_le.mp early).1]
  exact ⟨p,q.r,⟨⟨u,q.A z,q.B z,q.M,q.m,q.w,q.k,st,path,past,q.second,tu,q.strict,neg,
    fun x hx => (small x hx).trans_lt q.room,fun v hv a cap =>
      into _ ((image v hv a cap).contains hz)⟩⟩⟩

theorem represents.entry (h : q.represents b y σ) (pos : 0 < σ) (check : q.P.enters b) :
    Direct b y (Peak.entry b) :=
  h.direct fun _ v => v.entry_of_bounds pos check

end Travel
end

end AGlob.Basin.Peak.Exclusion

/-! The two entry groups reduced to the inequalities on exactly the
retained cells. Boxes may touch the boundary where the amplitude vanishes. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Comparison Plans

structure Entries : Prop where
  minimum : ∀ C, Tree.includes C trough troughRoot → ∃ q : Travel,
    ∀ b x r s t, C.has b r s t → AtMin b x r s t → TroughPoint b x →
      q.P.enters b ∧ q.represents b (physical b x) ((qw b-0.09)*r)
  crossing : ∀ C, Tree.includes C upward upwardRoot → ∃ q : Travel,
    ∀ b x r s t, C.has b r s t → AtUp b x r s t → UpPoint b x →
      q.P.enters b ∧ q.represents b (physical b x) 1

namespace Entries
variable {b : ℝ} {x : Pt} (h : Entries) (lo : 0.87899 ≤ b) (hi : b < 1)
include h lo hi

theorem trough_case (p : TroughPoint b x) : Direct b (physical b x) (entry b) := by
  obtain ⟨C,hC,r,s,t,box,key⟩ := minimum_cell lo hi p
  obtain ⟨q,hq⟩ := h.minimum C hC
  obtain ⟨g,f⟩ := hq b x r s t box key p
  exact f.entry key.1 g

theorem up_case (p : UpPoint b x) : Direct b (physical b x) (entry b) := by
  obtain ⟨C,hC,r,s,t,box,key⟩ := upward_cell lo hi p
  obtain ⟨q,hq⟩ := h.crossing C hC
  obtain ⟨g,f⟩ := hq b x r s t box key p
  exact f.entry zero_lt_one g

end Entries

end AGlob.Basin.Peak.Exclusion

/-! A finite family of leaves from a tree with no exclusions covers
its entire closed root box. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

namespace Tree
def filled : Tree → Bool
  | .flow => true
  | .skip _ => false
  | .split _ l r => filled l && filled r

def boxes (T : Tree) (C : Cell) : Set Cell := {u | includes u T C}

theorem finite (T : Tree) (C : Cell) : (boxes T C).Finite := by
  induction T generalizing C with
  | flow => exact Set.finite_singleton C
  | skip _ => exact Set.finite_empty
  | split i _ _ left right => exact (left (fork C i).1).union (right (fork C i).2)

theorem filled_has {b a s t : ℝ} {C : Cell} {T : Tree} (h : C.has b a s t)
    (f : T.filled = true) : ∃ U ∈ boxes T C, U.has b a s t := by
  induction T generalizing C with
  | flow => exact ⟨C,rfl,h⟩
  | skip _ => cases f
  | split i _ _ left right =>
    rw [filled,Bool.and_eq_true] at f
    rcases children h i with l|r
    · obtain ⟨U,hu,h⟩ := left l f.1
      exact ⟨U,Or.inl hu,h⟩
    · obtain ⟨U,hu,h⟩ := right r f.2
      exact ⟨U,Or.inr hu,h⟩
end Tree

noncomputable section
namespace Cell
def lo (C : Cell) : Input :=
  (C.beta.l/baseS,C.amp.l/baseS,C.s.l/baseS,C.t.l/baseS)
def hi (C : Cell) : Input :=
  (C.beta.h/baseS,C.amp.h/baseS,C.s.h/baseS,C.t.h/baseS)

theorem interval {J : IB} {x : ℝ} :
    J.holds x ↔ x ∈ Icc ((J.l:ℝ)/baseS) ((J.h:ℝ)/baseS) := by
  have p : 0 < (baseS : ℝ) := by norm_num [baseS]
  rw [mem_Icc,div_le_iff₀ p,le_div_iff₀ p]
  rfl

theorem has_iff {C : Cell} {b : ℝ} {u : Coord} :
    C.has b u.1 u.2.1 u.2.2 ↔ (b,u) ∈ Icc C.lo C.hi := by
  simp only [has,interval,mem_Icc,lo,hi,Prod.le_def]
  tauto
end Cell
end

end AGlob.Basin.Peak.Exclusion

/-! The integer endpoints of all three kinds of closed peak boxes.
The amplitude is strictly positive on actual peak inputs. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

structure Strip where
  l : ℕ
  h : ℕ
  s : ℕ
  t : ℕ
  deriving DecidableEq

def Strip.root (d : Strip) (l h : ℕ) :=
  cell l h d.l d.h (-(d.s:ℤ)) d.s (-(d.t:ℤ)) d.t

def mainStrip (r : Row) : Strip := ⟨r.lo*10^7,r.hi*10^7,r.s*10^6,r.t*10^6⟩
def lowStrip (r : Row) : Strip := {mainStrip r with l:=0,h:=r.lo*10^7}
def highStrip (r : Row) : Strip := {mainStrip r with h:=7250000000000,l:=r.hi*10^7}
def rootAt (r : Row) (d : Strip) := d.root (r.left*10000) (r.right*10000)

noncomputable section
def number (n : ℕ) : ℝ := n/10^12

def Strip.carries (d : Strip) (u : Coord) :=
  u.1 ∈ Icc (number d.l) (number d.h) ∧ u.2 ∈ offset (number d.s) (number d.t)

variable {r : Row} {b : ℝ} {u : Coord}

theorem Strip.has {d : Strip} {l h : ℕ} (p : b ∈ Icc (number l) (number h))
    (v : d.carries u) : (d.root l h).has b u.1 u.2.1 u.2.2 := by
  refine ⟨raw_inside ?_,raw_inside ?_,raw_inside ?_,raw_inside ?_⟩
  · simpa only [number,Int.cast_natCast] using p
  · simpa only [number,Int.cast_natCast] using v.1
  · simpa only [number,Int.cast_neg,Int.cast_natCast,neg_div] using v.2.1
  · simpa only [number,Int.cast_neg,Int.cast_natCast,neg_div] using v.2.2

theorem band_bounds (p : r.covers b) :
    number (r.left*10000) ≤ b ∧ b < number (r.right*10000) := by
  norm_num [number]
  constructor <;> linarith only [p.1,p.2]

theorem band_root {d : Strip} (p : r.covers b) (v : d.carries u) :
    (rootAt r d).has b u.1 u.2.1 u.2.2 :=
  Strip.has ⟨(band_bounds p).1,(band_bounds p).2.le⟩ v

theorem num_amp (n : ℕ) : number (n*10^7) = (n:ℝ)/100000 := by
  norm_num [number]; ring
theorem num_side (n : ℕ) : number (n*10^6) = (n:ℝ)/1000000 := by
  norm_num [number]; ring
theorem num_zero : number 0 = 0 := by norm_num [number]
theorem num_top : number 7250000000000 = 7.25 := by norm_num [number]

theorem main_root (h : Good r) (p : r.covers b) (v : u ∈ (r.band h).rect) :
    (rootAt r (mainStrip r)).has b u.1 u.2.1 u.2.2 := by
  apply band_root p (u:=u)
  simp only [Strip.carries,mainStrip,num_amp,num_side]
  exact ⟨v.1,v.2⟩

theorem low_root (h : Good r) (p : r.covers b) (v : u ∈ (r.band h).wide)
    (l : u.1 < (r.band h).l) :
    (rootAt r (lowStrip r)).has b u.1 u.2.1 u.2.2 := by
  apply band_root p (u:=u)
  simp only [Strip.carries,lowStrip,mainStrip,num_zero,num_amp,num_side]
  exact ⟨⟨v.1.1.le,l.le⟩,v.2⟩

theorem high_root (h : Good r) (p : r.covers b) (v : u ∈ (r.band h).wide)
    (l : (r.band h).h < u.1) :
    (rootAt r (highStrip r)).has b u.1 u.2.1 u.2.2 := by
  apply band_root p (u:=u)
  simp only [Strip.carries,highStrip,mainStrip,num_top,num_amp,num_side]
  exact ⟨⟨l.le,v.1.2⟩,v.2⟩
end

end AGlob.Basin.Peak.Exclusion

/-! The five entry rectangles and the integer test for moving their
points into the wide section of a selected band. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

structure Layer where
  base : ℕ
  d : Strip

def l1 : Layer := ⟨878990000000,0,2200000000000,20000000000,7000000000⟩
def l2 : Layer := ⟨904000000000,2200000000000,3400000000000,18000000000,5000000000⟩
def l3 : Layer := ⟨946000000000,3400000000000,4600000000000,12000000000,3000000000⟩
def l4 : Layer := ⟨980000000000,4600000000000,5750000000000,7000000000,1500000000⟩
def l5 : Layer := ⟨995000000000,5750000000000,7250000000000,2500000000,800000000⟩
def layers := [l1,l2,l3,l4,l5]

structure Job where
  left : ℕ
  right : ℕ
  d : Strip
  s : ℕ
  t : ℕ
  plan : Tree

def Job.root (j : Job) := j.d.root j.left j.right

def carriesJob (r : Row) (e : Layer) (j : Job) : Bool :=
  decide (j.d = e.d ∧ j.left ≤ max (r.left*10000) e.base ∧ r.right*10000 ≤ j.right ∧
    j.s ≤ r.s*10^6 ∧ j.t ≤ r.t*10^6)

def supplied (jobs : List Job) (r : Row) (e : Layer) : Bool :=
  decide (r.right*10000 ≤ e.base ∨ (e.d.s ≤ r.s*10^6 ∧ e.d.t ≤ r.t*10^6)) ||
    jobs.any (carriesJob r e)

variable {r : Row} {b : ℝ} {u : Coord} {e : Layer}

theorem num_mono {n m : ℕ} (a : n ≤ m) : number n ≤ number m := by
  exact div_le_div_of_nonneg_right (by exact_mod_cast a) (by norm_num)

theorem at_layer (h : u ∈ entry b) : u.1 ∈ Ioc 0 7.25 ∧
    ∃ e ∈ layers, number e.base ≤ b ∧ e.d.carries u := by
  rcases h with ⟨a,⟨c,d⟩,s⟩|⟨a,⟨c,d⟩,s⟩|⟨a,⟨c,d⟩,s⟩|⟨a,⟨c,d⟩,s⟩|⟨a,⟨c,d⟩,s⟩
  · refine ⟨⟨c,le_trans d (by norm_num)⟩,l1,by simp [layers],?_⟩
    norm_num [l1,Strip.carries,number] at a c d s ⊢
    exact ⟨a,⟨c.le,d⟩,s⟩
  · refine ⟨⟨lt_of_lt_of_le (by norm_num) c,le_trans d (by norm_num)⟩,l2,by simp [layers],?_⟩
    norm_num [l2,Strip.carries,number] at a c d s ⊢
    exact ⟨a,⟨c,d⟩,s⟩
  · refine ⟨⟨lt_of_lt_of_le (by norm_num) c,le_trans d (by norm_num)⟩,l3,by simp [layers],?_⟩
    norm_num [l3,Strip.carries,number] at a c d s ⊢
    exact ⟨a,⟨c,d⟩,s⟩
  · refine ⟨⟨lt_of_lt_of_le (by norm_num) c,le_trans d (by norm_num)⟩,l4,by simp [layers],?_⟩
    norm_num [l4,Strip.carries,number] at a c d s ⊢
    exact ⟨a,⟨c,d⟩,s⟩
  · refine ⟨⟨lt_of_lt_of_le (by norm_num) c,d⟩,l5,by simp [layers],?_⟩
    norm_num [l5,Strip.carries,number] at a c d s ⊢
    exact ⟨a,⟨c,d⟩,s⟩

theorem side_le {k n : ℕ} (s : k ≤ n*10^6) : number k ≤ (n:ℝ)/1000000 :=
  (num_mono s).trans_eq (num_side n)

theorem supplied_sound {jobs : List Job} (h : Good r) (p : r.covers b)
    (a : u.1 ∈ Ioc 0 7.25) (l : number e.base ≤ b) (v : e.d.carries u)
    (check : supplied jobs r e = true) :
    u ∈ (r.band h).wide ∨
    ∃ j ∈ jobs, j.root.has b u.1 u.2.1 u.2.2 ∧
      number j.s ≤ (r.band h).ds ∧ number j.t ≤ (r.band h).dt := by
  obtain ⟨lb,ub⟩ := band_bounds p
  simp only [supplied,Bool.or_eq_true,decide_eq_true_eq,List.any_eq_true,carriesJob] at check
  rcases check with (no|⟨s,t⟩)|⟨j,hj,eq,m,n,s,t⟩
  · exact False.elim ((not_le.mpr ub) ((num_mono no).trans l))
  · exact .inl ⟨a,offset_mono (side_le s) (side_le t) v.2⟩
  · have low : number j.left ≤ b := by
      rcases le_total (r.left*10000) e.base with k|k
      · rw [max_eq_right k] at m
        exact (num_mono m).trans l
      · rw [max_eq_left k] at m
        exact (num_mono m).trans lb
    have d : j.d.carries u := eq.symm ▸ v
    exact .inr ⟨j,hj,Strip.has ⟨low,ub.le.trans (num_mono n)⟩ d,side_le s,side_le t⟩

end AGlob.Basin.Peak.Exclusion

/-! Full midpoint plans for the peak section. The 41 central boxes,
82 progress boxes and 14 intermediate jobs are indexed by their actual row
or integer endpoints. All leaves in this module require flow checks. -/
namespace AGlob.Basin.Peak.Exclusion.Plans
set_option maxHeartbeats 320000000
set_option maxRecDepth 8192

def core0 : Tree := @TREE:core0@

def core1 : Tree := @TREE:core1@

def core2 : Tree := @TREE:core2@

def core3 : Tree := @TREE:core3@

def core4 : Tree := @TREE:core4@

def core5 : Tree := @TREE:core5@

def core6 : Tree := @TREE:core6@

def core7 : Tree := @TREE:core7@

def core8 : Tree := @TREE:core8@

def core9 : Tree := @TREE:core9@

def core10 : Tree := @TREE:core10@

def core11 : Tree := @TREE:core11@

def core12 : Tree := @TREE:core12@

def core13 : Tree := @TREE:core13@

def core14 : Tree := @TREE:core14@

def core15 : Tree := @TREE:core15@

def core16 : Tree := @TREE:core16@

def core17 : Tree := @TREE:core17@

def core18 : Tree := @TREE:core18@

def core19 : Tree := @TREE:core19@

def core20 : Tree := @TREE:core20@

def core21 : Tree := @TREE:core21@

def core22 : Tree := @TREE:core22@

def core23 : Tree := @TREE:core23@

def core24 : Tree := @TREE:core24@

def core25 : Tree := @TREE:core25@

def core26 : Tree := @TREE:core26@

def core27 : Tree := @TREE:core27@

def core28 : Tree := @TREE:core28@

def core29 : Tree := @TREE:core29@

def core30 : Tree := @TREE:core30@

def core31 : Tree := @TREE:core31@

def core32 : Tree := @TREE:core32@

def core33 : Tree := @TREE:core33@

def core34 : Tree := @TREE:core34@

def core35 : Tree := @TREE:core35@

def core36 : Tree := @TREE:core36@

def core37 : Tree := @TREE:core37@

def core38 : Tree := @TREE:core38@

def core39 : Tree := @TREE:core39@

def core40 : Tree := @TREE:core40@

def core (r : Row) : Tree :=
  if r.left = 87899000 then core0 else
  if r.left = 87905000 then core1 else
  if r.left = 87915000 then core2 else
  if r.left = 87929000 then core3 else
  if r.left = 87950000 then core4 else
  if r.left = 87980000 then core5 else
  if r.left = 88020000 then core6 else
  if r.left = 88070000 then core7 else
  if r.left = 88150000 then core8 else
  if r.left = 88250000 then core9 else
  if r.left = 88400000 then core10 else
  if r.left = 88600000 then core11 else
  if r.left = 88900000 then core12 else
  if r.left = 89300000 then core13 else
  if r.left = 89800000 then core14 else
  if r.left = 90400000 then core15 else
  if r.left = 91200000 then core16 else
  if r.left = 92200000 then core17 else
  if r.left = 93400000 then core18 else
  if r.left = 94600000 then core19 else
  if r.left = 95600000 then core20 else
  if r.left = 96600000 then core21 else
  if r.left = 97400000 then core22 else
  if r.left = 98000000 then core23 else
  if r.left = 98500000 then core24 else
  if r.left = 99000000 then core25 else
  if r.left = 99300000 then core26 else
  if r.left = 99500000 then core27 else
  if r.left = 99700000 then core28 else
  if r.left = 99800000 then core29 else
  if r.left = 99900000 then core30 else
  if r.left = 99950000 then core31 else
  if r.left = 99980000 then core32 else
  if r.left = 99990000 then core33 else
  if r.left = 99995000 then core34 else
  if r.left = 99998000 then core35 else
  if r.left = 99999000 then core36 else
  if r.left = 99999500 then core37 else
  if r.left = 99999800 then core38 else
  if r.left = 99999900 then core39 else
  if r.left = 99999950 then core40 else
  .skip 0
theorem core_checks : (rows.all fun r => (core r).filled) = true := by decide +kernel
theorem core_size : (rows.map fun r => (core r).count true).sum = 585 := by decide +kernel

def below0 : Tree := @TREE:below0@

def below1 : Tree := @TREE:below1@

def below2 : Tree := @TREE:below2@

def below3 : Tree := @TREE:below3@

def below4 : Tree := @TREE:below4@

def below5 : Tree := @TREE:below5@

def below6 : Tree := @TREE:below6@

def below7 : Tree := @TREE:below7@

def below8 : Tree := @TREE:below8@

def below9 : Tree := @TREE:below9@

def below10 : Tree := @TREE:below10@

def below11 : Tree := @TREE:below11@

def below12 : Tree := @TREE:below12@

def below13 : Tree := @TREE:below13@

def below14 : Tree := @TREE:below14@

def below15 : Tree := @TREE:below15@

def below16 : Tree := @TREE:below16@

def below17 : Tree := @TREE:below17@

def below18 : Tree := @TREE:below18@

def below19 : Tree := @TREE:below19@

def below20 : Tree := @TREE:below20@

def below21 : Tree := @TREE:below21@

def below22 : Tree := @TREE:below22@

def below23 : Tree := @TREE:below23@

def below24 : Tree := @TREE:below24@

def below25 : Tree := @TREE:below25@

def below26 : Tree := @TREE:below26@

def below27 : Tree := @TREE:below27@

def below28 : Tree := @TREE:below28@

def below29 : Tree := @TREE:below29@

def below30 : Tree := @TREE:below30@

def below31 : Tree := @TREE:below31@

def below32 : Tree := @TREE:below32@

def below33 : Tree := @TREE:below33@

def below34 : Tree := @TREE:below34@

def below35 : Tree := @TREE:below35@

def below36 : Tree := @TREE:below36@

def below37 : Tree := @TREE:below37@

def below38 : Tree := @TREE:below38@

def below39 : Tree := @TREE:below39@

def below40 : Tree := @TREE:below40@

def below (r : Row) : Tree :=
  if r.left = 87899000 then below0 else
  if r.left = 87905000 then below1 else
  if r.left = 87915000 then below2 else
  if r.left = 87929000 then below3 else
  if r.left = 87950000 then below4 else
  if r.left = 87980000 then below5 else
  if r.left = 88020000 then below6 else
  if r.left = 88070000 then below7 else
  if r.left = 88150000 then below8 else
  if r.left = 88250000 then below9 else
  if r.left = 88400000 then below10 else
  if r.left = 88600000 then below11 else
  if r.left = 88900000 then below12 else
  if r.left = 89300000 then below13 else
  if r.left = 89800000 then below14 else
  if r.left = 90400000 then below15 else
  if r.left = 91200000 then below16 else
  if r.left = 92200000 then below17 else
  if r.left = 93400000 then below18 else
  if r.left = 94600000 then below19 else
  if r.left = 95600000 then below20 else
  if r.left = 96600000 then below21 else
  if r.left = 97400000 then below22 else
  if r.left = 98000000 then below23 else
  if r.left = 98500000 then below24 else
  if r.left = 99000000 then below25 else
  if r.left = 99300000 then below26 else
  if r.left = 99500000 then below27 else
  if r.left = 99700000 then below28 else
  if r.left = 99800000 then below29 else
  if r.left = 99900000 then below30 else
  if r.left = 99950000 then below31 else
  if r.left = 99980000 then below32 else
  if r.left = 99990000 then below33 else
  if r.left = 99995000 then below34 else
  if r.left = 99998000 then below35 else
  if r.left = 99999000 then below36 else
  if r.left = 99999500 then below37 else
  if r.left = 99999800 then below38 else
  if r.left = 99999900 then below39 else
  if r.left = 99999950 then below40 else
  .skip 0
theorem below_checks : (rows.all fun r => (below r).filled) = true := by decide +kernel
theorem below_size : (rows.map fun r => (below r).count true).sum = 896 := by decide +kernel

def above0 : Tree := @TREE:above0@

def above1 : Tree := @TREE:above1@

def above2 : Tree := @TREE:above2@

def above3 : Tree := @TREE:above3@

def above4 : Tree := @TREE:above4@

def above5 : Tree := @TREE:above5@

def above6 : Tree := @TREE:above6@

def above7 : Tree := @TREE:above7@

def above8 : Tree := @TREE:above8@

def above9 : Tree := @TREE:above9@

def above10 : Tree := @TREE:above10@

def above11 : Tree := @TREE:above11@

def above12 : Tree := @TREE:above12@

def above13 : Tree := @TREE:above13@

def above14 : Tree := @TREE:above14@

def above15 : Tree := @TREE:above15@

def above16 : Tree := @TREE:above16@

def above17 : Tree := @TREE:above17@

def above18 : Tree := @TREE:above18@

def above19 : Tree := @TREE:above19@

def above20 : Tree := @TREE:above20@

def above21 : Tree := @TREE:above21@

def above22 : Tree := @TREE:above22@

def above23 : Tree := @TREE:above23@

def above24 : Tree := @TREE:above24@

def above25 : Tree := @TREE:above25@

def above26 : Tree := @TREE:above26@

def above27 : Tree := @TREE:above27@

def above28 : Tree := @TREE:above28@

def above29 : Tree := @TREE:above29@

def above30 : Tree := @TREE:above30@

def above31 : Tree := @TREE:above31@

def above32 : Tree := @TREE:above32@

def above33 : Tree := @TREE:above33@

def above34 : Tree := @TREE:above34@

def above35 : Tree := @TREE:above35@

def above36 : Tree := @TREE:above36@

def above37 : Tree := @TREE:above37@

def above38 : Tree := @TREE:above38@

def above39 : Tree := @TREE:above39@

def above40 : Tree := @TREE:above40@

def above (r : Row) : Tree :=
  if r.left = 87899000 then above0 else
  if r.left = 87905000 then above1 else
  if r.left = 87915000 then above2 else
  if r.left = 87929000 then above3 else
  if r.left = 87950000 then above4 else
  if r.left = 87980000 then above5 else
  if r.left = 88020000 then above6 else
  if r.left = 88070000 then above7 else
  if r.left = 88150000 then above8 else
  if r.left = 88250000 then above9 else
  if r.left = 88400000 then above10 else
  if r.left = 88600000 then above11 else
  if r.left = 88900000 then above12 else
  if r.left = 89300000 then above13 else
  if r.left = 89800000 then above14 else
  if r.left = 90400000 then above15 else
  if r.left = 91200000 then above16 else
  if r.left = 92200000 then above17 else
  if r.left = 93400000 then above18 else
  if r.left = 94600000 then above19 else
  if r.left = 95600000 then above20 else
  if r.left = 96600000 then above21 else
  if r.left = 97400000 then above22 else
  if r.left = 98000000 then above23 else
  if r.left = 98500000 then above24 else
  if r.left = 99000000 then above25 else
  if r.left = 99300000 then above26 else
  if r.left = 99500000 then above27 else
  if r.left = 99700000 then above28 else
  if r.left = 99800000 then above29 else
  if r.left = 99900000 then above30 else
  if r.left = 99950000 then above31 else
  if r.left = 99980000 then above32 else
  if r.left = 99990000 then above33 else
  if r.left = 99995000 then above34 else
  if r.left = 99998000 then above35 else
  if r.left = 99999000 then above36 else
  if r.left = 99999500 then above37 else
  if r.left = 99999800 then above38 else
  if r.left = 99999900 then above39 else
  if r.left = 99999950 then above40 else
  .skip 0
theorem above_checks : (rows.all fun r => (above r).filled) = true := by decide +kernel
theorem above_size : (rows.map fun r => (above r).count true).sum = 9020 := by decide +kernel

def link0 : Tree := @TREE:link0@

def link1 : Tree := @TREE:link1@

def link2 : Tree := @TREE:link2@

def link3 : Tree := @TREE:link3@

def link4 : Tree := @TREE:link4@

def link5 : Tree := @TREE:link5@

def link6 : Tree := @TREE:link6@

def link7 : Tree := @TREE:link7@

def link8 : Tree := @TREE:link8@

def link9 : Tree := @TREE:link9@

def link10 : Tree := @TREE:link10@

def link11 : Tree := @TREE:link11@

def link12 : Tree := @TREE:link12@

def link13 : Tree := @TREE:link13@

def jobs : List Job := [
  ⟨878990000000,879800000000,⟨0,2200000000000,20000000000,7000000000⟩,400000000,200000000,link0⟩,
  ⟨879800000000,882500000000,⟨0,2200000000000,20000000000,7000000000⟩,900000000,400000000,link1⟩,
  ⟨882500000000,893000000000,⟨0,2200000000000,20000000000,7000000000⟩,1500000000,600000000,link2⟩,
  ⟨893000000000,974000000000,⟨0,2200000000000,20000000000,7000000000⟩,2200000000,800000000,link3⟩,
  ⟨974000000000,999800000000,⟨0,2200000000000,20000000000,7000000000⟩,2600000000,900000000,link4⟩,
  ⟨999800000000,1000000000000,⟨0,2200000000000,20000000000,7000000000⟩,2500000000,800000000,link5⟩,
  ⟨904000000000,974000000000,⟨2200000000000,3400000000000,18000000000,5000000000⟩,2200000000,800000000,link6⟩,
  ⟨974000000000,999800000000,⟨2200000000000,3400000000000,18000000000,5000000000⟩,2600000000,900000000,link7⟩,
  ⟨999800000000,1000000000000,⟨2200000000000,3400000000000,18000000000,5000000000⟩,2500000000,800000000,link8⟩,
  ⟨946000000000,974000000000,⟨3400000000000,4600000000000,12000000000,3000000000⟩,2200000000,800000000,link9⟩,
  ⟨974000000000,999800000000,⟨3400000000000,4600000000000,12000000000,3000000000⟩,2600000000,900000000,link10⟩,
  ⟨999800000000,1000000000000,⟨3400000000000,4600000000000,12000000000,3000000000⟩,2500000000,800000000,link11⟩,
  ⟨980000000000,999800000000,⟨4600000000000,5750000000000,7000000000,1500000000⟩,2600000000,900000000,link12⟩,
  ⟨999800000000,1000000000000,⟨4600000000000,5750000000000,7000000000,1500000000⟩,2500000000,800000000,link13⟩]
theorem links_checks : (jobs.all fun j => j.plan.filled) = true := by decide +kernel
theorem links_size : (jobs.map fun j => j.plan.count true).sum = 3145 := by decide +kernel
theorem enough : (rows.all fun r => layers.all (supplied jobs r)) = true := by decide +kernel
end AGlob.Basin.Peak.Exclusion.Plans

/-! The 14 intermediate jobs and 82 outer amplitude boxes suffice for
all of the noncontracting peak returns. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Comparison Plans Bio.oncolytic_virotherapy_abernathy_conjecture

def sectionProof (q : Travel) (C : Cell) :=
  ∀ b : ℝ, 0.87899 ≤ b → b < 1 → ∀ u : Coord, C.has b u.1 u.2.1 u.2.2 → 0 < u.1 →
    InNonnegOrthant (put b u) → q.represents b (put b u) u.1

def Transfers : Prop :=
  ∀ j ∈ jobs, ∀ C ∈ j.plan.boxes j.root, ∃ q : Travel,
    sectionProof q C ∧ q.P.positive ∧ high q.P.a < 7.25 ∧ q.P.sides (number j.s) (number j.t)

structure Outer (r : Row) (D : Band) : Prop where
  low : ∀ C ∈ (below r).boxes (rootAt r (lowStrip r)), ∃ q : Travel,
    sectionProof q C ∧ q.P.growing D
  high : ∀ C ∈ (above r).boxes (rootAt r (highStrip r)), ∃ q : Travel,
    sectionProof q C ∧ q.P.falling D

variable {b : ℝ} {r : Row} {u : Coord} {h : Good r}
  (hr : r ∈ rows) (lo : 0.87899 ≤ b) (hi : b < 1) (p : r.covers b)

include hr lo hi p

theorem Transfers.transfer (tr : Transfers) (v : u ∈ entry b) (z : InNonnegOrthant (put b u)) :
    u ∈ (r.band h).wide ∨ Direct b (put b u) (r.band h).wide := by
  obtain ⟨a,e,he,l,w⟩ := at_layer v
  have check := List.all_eq_true.mp (List.all_eq_true.mp enough r hr) e he
  rcases supplied_sound h p a l w check with f|⟨j,hj,h0,s,t⟩
  · exact .inl f
  obtain ⟨C,hC,hc⟩ := Tree.filled_has h0 (List.all_eq_true.mp links_checks j hj)
  obtain ⟨q,x,pos,top,sides⟩ := tr j hj C hC
  refine .inr ((x b lo hi u hc a.1 z).direct ?_)
  intro d hd
  exact ⟨⟨hd.pos pos a.1,hd.1.2.trans top.le⟩,offset_mono s t (hd.offsets sides)⟩

theorem Outer.progress (tr : Transfers) (e : Entries) (o : Outer r (r.band h)) :
    ProgressCheck b (r.band h) where
  lower := by
    intro u v z w
    obtain ⟨C,hC,hc⟩ := Tree.filled_has (low_root h p v w) (List.all_eq_true.mp below_checks r hr)
    obtain ⟨q,x,g⟩ := o.low C hC
    exact (x b lo hi u hc v.1.1 z).direct fun _ a => a.low_case g v.1.1
  upper := by
    intro u v z w
    obtain ⟨C,hC,hc⟩ := Tree.filled_has (high_root h p v w) (List.all_eq_true.mp above_checks r hr)
    obtain ⟨q,x,g⟩ := o.high C hC
    exact (x b lo hi u hc v.1.1 z).direct fun _ a => a.high_case g v.1.1
  intermediate := fun _ v z => tr.transfer hr lo hi p v z
  trough := fun _ v => e.trough_case lo hi v
  upward := fun _ v => e.up_case lo hi v

end AGlob.Basin.Peak.Exclusion

/-! Interval evaluation of both rational profiles on every closed core box. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

def tri (x : IB) (i j k : ℤ) := (IB.num i).add (x.mul ((IB.num j).add (x.mul (IB.num k))))

theorem tri_holds {x : IB} {t : ℝ} (h : x.holds t) (i j k : ℤ) :
    (tri x i j k).holds (quad t i j k) :=
  (IB.holds.num i).add (h.mul ((IB.holds.num j).add (h.mul (IB.holds.num k))))

theorem h2 : (IB.num 2).holds 2 := by simpa using IB.holds.num 2
theorem h12 : (IB.num 12).holds 12 := by simpa using IB.holds.num 12
theorem h88 : (IB.num 88).holds 88 := by simpa using IB.holds.num 88
theorem h100 : (IB.num 100).holds 100 := by simpa using IB.holds.num 100
theorem hScale : (IB.num 100000000).holds 100000000 := by simpa using IB.holds.num 100000000

namespace Cell
variable (C : Cell)
def px := (((IB.num 100).mul C.beta).sub (IB.num 88)).divPos (IB.num 12)
def py := ((IB.num 2).mul C.amp).divPos (C.amp.add (IB.num 2))

def curve (a b c d : IB) :=
  (a.add (C.py.mul (b.add (C.py.mul (c.add (C.py.mul d)))))).divPos (IB.num 100000000)
def fs := C.curve (tri C.px 52501590 (-6169842) 130873)
  (tri C.px 9369718 5341731 707284) (tri C.px 585474 (-1674239) (-1518183))
  (tri C.px 1424701 (-770773) 1298672)
def ft := C.curve (tri C.px 3001448 292770 (-45058))
  (tri C.px (-338050) (-290407) 976) (tri C.px (-125335) 79261 128666)
  (tri C.px (-75482) 56548 (-122642))

variable {C} {b a : ℝ}

theorem px_holds (h : C.beta.holds b) : C.px.holds ((100*b-88)/12) :=
  ((h100.mul h).sub h88).divPos h12 (by decide)

theorem py_holds (h : C.amp.holds a) (p : 0 < (C.amp.add (IB.num 2)).l) :
    C.py.holds (2*a/(a+2)) :=
  (h2.mul h).divPos (h.add h2) p

theorem curve_holds {A B D E : IB} {i j k l t : ℝ} (y : C.py.holds t)
    (u : A.holds i) (v : B.holds j) (w : D.holds k) (p : E.holds l) :
    (C.curve A B D E).holds ((i+t*(j+t*(k+t*l)))/100000000) :=
  (u.add (y.mul (v.add (y.mul (w.add (y.mul p)))))).divPos hScale (by decide)

theorem fs_holds (h : C.beta.holds b) (v : C.amp.holds a) (p : 0 < (C.amp.add (IB.num 2)).l) :
    C.fs.holds (offS b a) := by
  have x := px_holds h
  have y := py_holds v p
  have g := curve_holds y
    (tri_holds x 52501590 (-6169842) 130873)
    (tri_holds x 9369718 5341731 707284)
    (tri_holds x 585474 (-1674239) (-1518183))
    (tri_holds x 1424701 (-770773) 1298672)
  norm_num only [Int.cast_neg,Int.cast_ofNat] at g
  exact g

theorem ft_holds (h : C.beta.holds b) (v : C.amp.holds a) (p : 0 < (C.amp.add (IB.num 2)).l) :
    C.ft.holds (offT b a) := by
  have x := px_holds h
  have y := py_holds v p
  have g := curve_holds y
    (tri_holds x 3001448 292770 (-45058))
    (tri_holds x (-338050) (-290407) 976)
    (tri_holds x (-125335) 79261 128666)
    (tri_holds x (-75482) 56548 (-122642))
  norm_num only [Int.cast_neg,Int.cast_ofNat] at g
  exact g

end Cell

end AGlob.Basin.Peak.Exclusion

/-! Positivity of the section chart and containment of each inner box
in its own parameter band's closed rectangular section. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

namespace Cell
variable (C : Cell)

def coreZ := C.q.add (C.amp.mul (one.sub (C.fs.add C.s)))
def coreW := (C.v.add C.amp).mul (one.sub (C.amp.mul (C.ft.add C.t)))

def positive : Bool :=
  decide (0 < C.den.l ∧ 0 < (C.amp.add (IB.num 2)).l ∧ 0 < (C.q.add C.amp).l ∧
    0 < C.coreZ.l ∧ 0 < C.coreW.l)

def narrow (J : IB) := decide (J.l < J.h)

def geometry (r : Row) : Bool :=
  let d := rootAt r (mainStrip r)
  decide (0 < C.beta.l ∧ C.beta.l < baseS) &&
    narrow C.beta && narrow C.amp && narrow C.s && narrow C.t &&
    C.amp.inside d.amp && C.s.inside d.s && C.t.inside d.t

variable {C} {b : ℝ} {u : Coord} {r : Row}

theorem positive_start (w : C.has b u.1 u.2.1 u.2.2) (bp : 0 < b) (h : C.positive = true) :
    0 < Peak.Z b u ∧ 0 < Peak.W b u := by
  obtain ⟨hb,ha,hs,ht⟩ := w
  simp only [positive,decide_eq_true_eq] at h
  obtain ⟨den,good,_,z,t⟩ := h
  have B := v_bound hb bp den
  have Q := q_bound hb bp den
  have S := fs_holds hb ha good
  have T := ft_holds hb ha good
  have e : Peak.Y b u + shiftQ b = qw b/b + u.1 := by
    unfold Peak.Y shiftQ
    rw [sub_mul,one_mul,mul_div_cancel₀ _ bp.ne']
    ring
  refine ⟨(Q.add (ha.mul (h1.sub (S.add hs)))).pos z,?_⟩
  rw [Peak.W,e]
  exact ((B.add ha).mul (h1.sub (ha.mul (T.add ht)))).pos t

theorem raw_range {l h : ℤ} {x : ℝ} (a : (raw l h).holds x) :
    x ∈ Icc ((l:ℝ)/10^12) ((h:ℝ)/10^12) := by
  norm_num [IB.holds,raw,baseS] at a
  constructor <;> linarith only [a.1,a.2]

theorem left_ok (g : C.geometry r = true) : C.lo.1 ∈ Ioo (0:ℝ) 1 := by
  simp only [geometry,Bool.and_eq_true,decide_eq_true_eq] at g
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨p,q⟩,_⟩,_⟩,_⟩,_⟩,_⟩,_⟩,_⟩ := g
  show 0 < (C.beta.l:ℝ)/baseS ∧ (C.beta.l:ℝ)/baseS < 1
  refine ⟨div_pos (by exact_mod_cast p) ib_zero, (div_lt_iff₀ ib_zero).mpr ?_⟩
  rw [one_mul]
  exact_mod_cast q

theorem valid_widths (g : C.geometry r = true) :
    ∀ i, 0 < Comparison.enlargedWidth C.lo C.hi i := by
  simp only [geometry,Bool.and_eq_true,decide_eq_true_eq,narrow] at g
  obtain ⟨⟨⟨⟨⟨⟨⟨_,x⟩,y⟩,z⟩,t⟩,_⟩,_⟩,_⟩ := g
  have d {J : IB} (j : J.l < J.h) : 0 < (J.h:ℝ)/baseS - (J.l:ℝ)/baseS :=
    sub_pos.mpr (div_lt_div_of_pos_right (by exact_mod_cast j) ib_zero)
  intro i
  fin_cases i <;> simp [Comparison.enlargedWidth,Comparison.coords,lo,hi]
  · exact sub_pos.mp (d x)
  · exact sub_pos.mp (d y)
  · exact sub_pos.mp (d z)
  · exact sub_pos.mp (d t)

theorem contained (h : Good r) (g : C.geometry r = true) (w : C.has b u.1 u.2.1 u.2.2) :
    u ∈ (r.band h).rect := by
  simp only [geometry,Bool.and_eq_true] at g
  obtain ⟨⟨⟨_,a⟩,s⟩,t⟩ := g
  have u1 := raw_range (w.2.1.widen _ a)
  have u2 := raw_range (w.2.2.1.widen _ s)
  have u3 := raw_range (w.2.2.2.widen _ t)
  simp only [Int.cast_natCast,Int.cast_neg,neg_div,show ∀ n : ℕ, (n:ℝ)/10^12 = number n from fun _ => rfl,
    mainStrip,num_side,num_amp] at u1 u2 u3
  exact ⟨u1,u2,u3⟩

end Cell

end AGlob.Basin.Peak.Exclusion

/-! Every retained contracting box has strictly positive side lengths.
The real peak chart starts within the nonnegative orthant on its whole domain. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

namespace Tree
def every (f : Cell → Bool) : Tree → Cell → Bool
  | .flow, C => f C
  | .skip _, _ => true
  | .split i l r, C => every f l (fork C i).1 && every f r (fork C i).2

theorem each {f : Cell → Bool} {T : Tree} {C U : Cell} (check : T.every f C = true)
    (w : U ∈ T.boxes C) : f U = true := by
  induction T generalizing C with
  | flow =>
    have e : U = C := w
    exact e.symm ▸ check
  | skip _ => exact False.elim w
  | split i l r left right =>
    rw [every,Bool.and_eq_true] at check
    exact Or.elim w (left check.1) (right check.2)
end Tree

open Plans
def coreBoxes (r : Row) := (core r).boxes (rootAt r (mainStrip r))
def coreGood (r : Row) (C : Cell) := C.geometry r && C.positive
set_option maxHeartbeats 240000000 in
theorem core_ok : (rows.all fun r =>
    (core r).every (coreGood r) (rootAt r (mainStrip r))) = true := by decide +kernel

variable {r : Row} {C : Cell}

theorem core_properties (hr : r ∈ rows) (hc : C ∈ coreBoxes r) :
    C.geometry r = true ∧ C.positive = true :=
  Bool.and_eq_true _ _ |>.mp (Tree.each (List.all_eq_true.mp core_ok r hr) hc)

theorem core_start (hr : r ∈ rows) (h : Good r) (hc : C ∈ coreBoxes r) (v : Input)
    (w : v ∈ live (Icc C.lo C.hi)) : v.2 ∈ (r.band h).rect ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2 := by
  obtain ⟨g,p⟩ := core_properties hr hc
  have hw := (Cell.has_iff (b:=v.1) (u:=v.2)).mpr w.1
  exact ⟨Cell.contained h g hw,Cell.positive_start hw w.2.1 p⟩

end AGlob.Basin.Peak.Exclusion

/-! The arithmetic and polynomial data still required for each of the
585 contracting boxes. Domain, geometry and initial signs are already proved. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Comparison Comparison.Analytic Plans Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def weightRow (r : Row) : ℝ :=
  if r.left < 88500000 then 0.01 else if r.left < 95000000 then 0.04 else 0.085

theorem weight_pos (r : Row) : 0 < weightRow r := by
  unfold weightRow
  split_ifs <;> norm_num

def Output.get (P : Output) : Fin 4 → Grid.Model := ![P.ratio,P.a,P.s,P.t]

structure Inner (C : Cell) (D : Band) (μ : ℝ) extends Travel where
  Y : Fin 4 → CVec → CVec → ℂ
  early : 1 < low T
  chart : ∀ i, algebraic (fun z => pack (c z) 1 i)
  input : ∀ i, algebraic (fun z => x z i)
  guard : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec, (∀ j, ‖y j-v j‖ ≤ r*w j) →
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube (c z) y ρ M w k ∧ ((c z).accel y 1).re + ρ*M < 0
  formula : ∀ i, i ≠ 0 → Grid.Expression (expanded r B w) fullVars (fun u => Y i u.1 u.2)
  model : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → ∀ i, i ≠ 0 → Grid.Encloses (P.get i) z (Y i z y)
  small : ∀ i, i ≠ 0 → boxBound C.lo C.hi μ (P.get i) i < 0.999999
  interior : InteriorChecks D C.lo C.hi P.get
  real : ∀ v ∈ live (Icc C.lo C.hi), let z := zeta C.lo C.hi v
    ∃ units : Units, c z = units.chart v.1 ∧ x z = units.coord v.1 (startAt v) ∧
      Stamps z steps (clock C.lo C.hi T.a v) ∧ ∀ y : State, ∀ i : Fin 4, i ≠ 0 →
        coords (0,read v.1 y) i = (Y i z (units.coord v.1 y)).re

variable {r : Row} {C : Cell} {h : Good r} {μ : ℝ}

def Inner.leaf (hr : r ∈ rows) (hc : C ∈ coreBoxes r) (x : Inner C (r.band h) μ) :
    ContractLeaf (r.band h) μ :=
  ⟨C.lo,C.hi,x.T,x.P.get,x.m,x.M,x.a,x.r,x.c,x.x,x.A,x.B,x.steps,x.w,x.k,x.Y,
    Cell.valid_widths (core_properties hr hc).1,core_start hr h hc,
    x.early,x.radius,x.pos,x.slope,x.second,x.initial,x.strict,x.room,x.chart,x.input,
    x.init,x.path,x.tube,x.value,x.center,x.guard,x.formula,x.model,x.small,x.interior,x.real⟩

theorem fixed_coverage (hr : r ∈ rows) (h : Good r) (b : ℝ) (hb : r.covers b)
    (u : Coord) (hu : u ∈ (r.band h).rect) :
    ∃ C ∈ coreBoxes r, (b,u) ∈ Icc C.lo C.hi := by
  obtain ⟨C,hC,hc⟩ := Tree.filled_has (main_root h hb hu) (List.all_eq_true.mp core_checks r hr)
  exact ⟨C,hC,Cell.has_iff.mp hc⟩
end

end AGlob.Basin.Peak.Exclusion

/-! All remaining assumptions refer to the specific integration cells
and the comparisons between times from pairs of contracting cells. -/
namespace AGlob.Basin.Peak.Exclusion
open Set
set_option maxHeartbeats 2600000
set_option maxRecDepth 8192

open Comparison Plans
noncomputable section

structure RowData (r : Row) (h : Good r) where
  atCell : ∀ C : coreBoxes r, Inner C.val (r.band h) (weightRow r)
  crossings : ∀ C D : coreBoxes r, C ≠ D →
    C.val.lo ≤ D.val.hi → D.val.lo ≤ C.val.hi →
    let a := C.val.lo ⊔ D.val.lo
    |clock C.val.lo C.val.hi (atCell C).T.a a - clock D.val.lo D.val.hi (atCell D).T.a a| +
      Grid.value (atCell C).T.r + Grid.value (atCell D).T.r < 0.00191

variable {r : Row} {h : Good r}

def RowData.cover (d : RowData r h) (hr : r ∈ rows) : BandCover r (r.band h) := by
  let f : coreBoxes r → ContractLeaf (r.band h) (weightRow r) :=
    fun C => Inner.leaf hr C.property (d.atCell C)
  haveI : Finite (coreBoxes r) := Set.Finite.to_subtype (Tree.finite _ _)
  refine ⟨weightRow r,weight_pos r,Set.range f,Set.finite_range f,?_,?_,?_⟩
  · rintro _ ⟨C,rfl⟩
    exact Cell.left_ok (core_properties hr C.property).1
  · intro b hb u hu
    obtain ⟨C,hC,hc⟩ := fixed_coverage hr h b hb u hu
    exact ⟨f ⟨C,hC⟩,Set.mem_range_self _,hc⟩
  · rintro _ ⟨C,rfl⟩ _ ⟨D,rfl⟩ ne
    intro a b
    change |clock C.val.lo C.val.hi (d.atCell C).T.a (C.val.lo ⊔ D.val.lo) -
      clock D.val.lo D.val.hi (d.atCell D).T.a (C.val.lo ⊔ D.val.lo)| +
      Grid.value (d.atCell C).T.r + Grid.value (d.atCell D).T.r < 0.00191
    exact d.crossings C D (fun e => ne (congrArg f e)) a b

structure LocalCertificates : Prop where
  entries : Entries
  links : Transfers
  core : ∀ r ∈ rows, ∀ h : Good r, Nonempty (RowData r h)
  outer : ∀ r ∈ rows, ∀ h : Good r, Outer r (r.band h)

theorem LocalCertificates.boxes (d : LocalCertificates) : BoxCertificates := by
  intro r hr h
  obtain ⟨x⟩ := d.core r hr h
  exact ⟨⟨x.cover hr⟩,fun _ lo hi p => (d.outer r hr h).progress hr lo hi p d.links d.entries⟩

theorem LocalCertificates.events (d : LocalCertificates) : LocalEvents := d.boxes.events

end

end AGlob.Basin.Peak.Exclusion

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
theorem wide_of_local_checks (d : Exclusion.LocalCertificates) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_boxes d.boxes
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Exclusion.hc
#print axioms AGlob.Basin.Peak.Exclusion.hj
#print axioms AGlob.Basin.Peak.Exclusion.series
#print axioms AGlob.Basin.Peak.Exclusion.Cell.q_bound
#print axioms AGlob.Basin.Peak.Exclusion.Cell.h_bound
#print axioms AGlob.Basin.Peak.Exclusion.Cell.exclude_min
#print axioms AGlob.Basin.Peak.Exclusion.Cell.exclude_up
#print axioms AGlob.Basin.Peak.Exclusion.excluded
#print axioms AGlob.Basin.Peak.Exclusion.children
#print axioms AGlob.Basin.Peak.Exclusion.Tree.sound
#print axioms AGlob.Basin.Peak.Exclusion.Tree.branch
#print axioms AGlob.Basin.Peak.Exclusion.minimum_values
#print axioms AGlob.Basin.Peak.Exclusion.upward_values
#print axioms AGlob.Basin.Peak.Exclusion.raw_inside
#print axioms AGlob.Basin.Peak.Exclusion.Plans.trough_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.upward_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.trough_size
#print axioms AGlob.Basin.Peak.Exclusion.Plans.upward_size
#print axioms AGlob.Basin.Peak.Exclusion.minimum_cell
#print axioms AGlob.Basin.Peak.Exclusion.upward_cell
#print axioms AGlob.Basin.Peak.Exclusion.in_range
#print axioms AGlob.Basin.Peak.Exclusion.Output.Holds.contains
#print axioms AGlob.Basin.Peak.Exclusion.Output.Contains.low_case
#print axioms AGlob.Basin.Peak.Exclusion.Output.Contains.high_case
#print axioms AGlob.Basin.Peak.Exclusion.offset_mono
#print axioms AGlob.Basin.Peak.Exclusion.Output.Contains.entry_of_bounds
#print axioms AGlob.Basin.Peak.Exclusion.Travel.represents.direct
#print axioms AGlob.Basin.Peak.Exclusion.Travel.represents.entry
#print axioms AGlob.Basin.Peak.Exclusion.Entries.trough_case
#print axioms AGlob.Basin.Peak.Exclusion.Entries.up_case
#print axioms AGlob.Basin.Peak.Exclusion.Tree.finite
#print axioms AGlob.Basin.Peak.Exclusion.Tree.filled_has
#print axioms AGlob.Basin.Peak.Exclusion.Cell.has_iff
#print axioms AGlob.Basin.Peak.Exclusion.Strip.has
#print axioms AGlob.Basin.Peak.Exclusion.band_bounds
#print axioms AGlob.Basin.Peak.Exclusion.main_root
#print axioms AGlob.Basin.Peak.Exclusion.low_root
#print axioms AGlob.Basin.Peak.Exclusion.high_root
#print axioms AGlob.Basin.Peak.Exclusion.at_layer
#print axioms AGlob.Basin.Peak.Exclusion.supplied_sound
#print axioms AGlob.Basin.Peak.Exclusion.Plans.core_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.core_size
#print axioms AGlob.Basin.Peak.Exclusion.Plans.below_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.below_size
#print axioms AGlob.Basin.Peak.Exclusion.Plans.above_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.above_size
#print axioms AGlob.Basin.Peak.Exclusion.Plans.links_checks
#print axioms AGlob.Basin.Peak.Exclusion.Plans.links_size
#print axioms AGlob.Basin.Peak.Exclusion.Plans.enough
#print axioms AGlob.Basin.Peak.Exclusion.Transfers.transfer
#print axioms AGlob.Basin.Peak.Exclusion.Outer.progress
#print axioms AGlob.Basin.Peak.Exclusion.Cell.fs_holds
#print axioms AGlob.Basin.Peak.Exclusion.Cell.ft_holds
#print axioms AGlob.Basin.Peak.Exclusion.Cell.positive_start
#print axioms AGlob.Basin.Peak.Exclusion.Cell.left_ok
#print axioms AGlob.Basin.Peak.Exclusion.Cell.valid_widths
#print axioms AGlob.Basin.Peak.Exclusion.Cell.contained
#print axioms AGlob.Basin.Peak.Exclusion.Tree.each
#print axioms AGlob.Basin.Peak.Exclusion.core_ok
#print axioms AGlob.Basin.Peak.Exclusion.core_properties
#print axioms AGlob.Basin.Peak.Exclusion.core_start
#print axioms AGlob.Basin.Peak.Exclusion.weight_pos
#print axioms AGlob.Basin.Peak.Exclusion.Inner.leaf
#print axioms AGlob.Basin.Peak.Exclusion.fixed_coverage
#print axioms AGlob.Basin.Peak.Exclusion.RowData.cover
#print axioms AGlob.Basin.Peak.Exclusion.LocalCertificates.boxes
#print axioms AGlob.Basin.Peak.Exclusion.LocalCertificates.events
#print axioms AGlob.Basin.Peak.wide_of_local_checks
```

### File `AASModel`

```lean
/-
Checks of the exact dyadic output records on the contracting section.
By @0thomas with Codex (GPT-6). Supplement to the work in desk #17917.
This module proves the soundness of the Boolean tests for the image,
the three derivative rows and the common lower corner of each overlap.
The tests apply to the exported polynomials with their error bounds.
The construction of those enclosures from the equation is a separate task.
-/
import AASLocalTests

set_option format.width 180

/-! Integer interval enclosures for the dyadic output records. The
finite sums are written recursively for efficient reduction in the kernel. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def dyad (n : ℤ) : IB :=
  let v := (n*baseS)/Grid.scale
  ⟨v,v+1⟩

theorem dyad_bound (n : ℤ) : (dyad n).holds (value n) := by
  have p := Grid.scale_pos
  have g : (0:ℝ) < Grid.scale := Grid.scale_real
  rw [IB.holds,Grid.value,div_mul_eq_mul_div,le_div_iff₀ g,div_le_iff₀ g]
  dsimp [dyad]
  constructor
  · exact_mod_cast Int.ediv_mul_le (n*baseS) p.ne'
  · exact_mod_cast (Int.lt_ediv_add_one_mul_self (n*baseS) p).le

theorem point_bound (n : ℤ) : (IB.point n).holds ((n:ℝ)/baseS) := by
  simp [IB.point,IB.holds,div_mul_cancel₀ _ ib_zero.ne']

def bigger (x y : IB) : IB := ⟨max x.l y.l,max x.h y.h⟩
def mag (x : IB) := bigger x x.neg

theorem bigger_bound {x y : IB} {a b : ℝ} (h : x.holds a) (k : y.holds b) :
    (bigger x y).holds (max a b) := by
  simp only [IB.holds,bigger,Int.cast_max,max_mul_of_nonneg _ _ ib_zero.le]
  exact ⟨max_le_max h.1 k.1,max_le_max h.2 k.2⟩

theorem mag_bound {x : IB} {a : ℝ} (h : x.holds a) : (mag x).holds |a| := by
  rw [abs_eq_max_neg]
  exact bigger_bound h h.neg

def accum (f : ℕ → IB) : ℕ → IB
  | 0 => IB.num 0
  | n+1 => (accum f n).add (f n)

theorem accum_bound {f : ℕ → IB} {x : ℕ → ℝ} (h : ∀ i, (f i).holds (x i)) (n : ℕ) :
    (accum f n).holds (∑ i ∈ Finset.range n, x i) := by
  induction n with
  | zero => rw [Finset.range_zero,Finset.sum_empty]; exact h0
  | succ n ih => rw [Finset.sum_range_succ]; exact ih.add (h n)

def idx (k : ℕ) : Index := ⟨k%70,Nat.mod_lt _ (by decide)⟩
def sum70 (f : Index → IB) := accum (fun i => f (idx i)) 70
def rest (f : Index → IB) := sum70 fun i => if i = 0 then IB.num 0 else f i

theorem bound70 {f : Index → IB} {x : Index → ℝ} (h : ∀ i, (f i).holds (x i)) :
    (sum70 f).holds (∑ i, x i) := by
  have a := accum_bound (fun i => h (idx i)) 70
  rw [← Fin.sum_univ_eq_sum_range] at a
  simpa only [sum70,idx,Nat.mod_eq_of_lt (Fin.isLt _),Fin.eta] using a

theorem rest_bound {f : Index → IB} {x : Index → ℝ} (h : ∀ i, (f i).holds (x i)) :
    (rest f).holds (∑ i ∈ Finset.univ.erase (0:Index), x i) := by
  have v : (∑ i, if i = (0:Index) then 0 else x i) =
      ∑ i ∈ Finset.univ.erase (0:Index), x i := by
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ (0:Index)),if_pos rfl,add_zero]
    exact Finset.sum_congr rfl fun i hi => if_neg (Finset.mem_erase.mp hi).1
  rw [←v]
  apply bound70
  intro i
  split
  · exact h0
  · exact h i

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Closed-box centers, half widths, normalization, weights, and
conversion of the section limits from integer units. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def half := thousandths 500
def threeQ := thousandths 750
def threeH := thousandths 1500
def twoF := thousandths 400
def twoT := (IB.num 2).divPos (IB.num 3)
def quota := IB.point 999999000000000000000000
def slack := IB.point 1910000000000000000000

theorem hhalf : half.holds (1/2) := by norm_num [half,thousandths,IB.holds,IB.point,baseS]
theorem hQ : threeQ.holds (3/4) := by norm_num [threeQ,thousandths,IB.holds,IB.point,baseS]
theorem hH : threeH.holds (3/2) := by norm_num [threeH,thousandths,IB.holds,IB.point,baseS]
theorem h2F : twoF.holds (2/5) := by norm_num [twoF,thousandths,IB.holds,IB.point,baseS]
theorem h3 : (IB.num 3).holds 3 := by simpa using IB.holds.num 3
theorem h2T : twoT.holds (2/3) := h2.divPos h3 (by decide)
theorem hquota : quota.holds 0.999999 := by norm_num [quota,IB.holds,IB.point,baseS]
theorem hslack : slack.holds 0.00191 := by norm_num [slack,IB.holds,IB.point,baseS]

def bound (r : Row) : IB :=
  if r.left < 88500000 then thousandths 10 else if r.left < 95000000 then thousandths 40
  else thousandths 85

def weight (r : Row) (i : Fin 4) : IB :=
  if i = 1 then one else if i = 2 then bound r else if i = 3 then twoF.mul (bound r) else IB.num 0

def interval (C : Cell) (i : Fin 4) :=
  if i = 0 then C.beta else if i = 1 then C.amp else if i = 2 then C.s else C.t

def middle (C : Cell) (i : Fin 4) := IB.point ((interval C i).l+(interval C i).h) |>.mul half
def widthAt (C : Cell) (i : Fin 4) :=
  let d := IB.point ((interval C i).h-(interval C i).l)
  if i = 0 then half.mul d else threeQ.mul d
def speedAt (r : Row) (C : Cell) (i : Fin 4) := (weight r i).divPos (widthAt C i)

def ampLim (n : ℕ) := IB.point (n*10000000000000000000)
def sideLim (n : ℕ) := IB.point (n*1000000000000000000)
def radial (i : Index) := power twoT ((E i).2.1+(E i).2.2.1+(E i).2.2.2)

variable (r : Row) (C : Cell) (i : Fin 4)
theorem bound_hold : (bound r).holds (weightRow r) := by
  unfold bound weightRow
  split_ifs <;> norm_num [thousandths,IB.holds,IB.point,baseS]

theorem weight_hold : (weight r i).holds (axisWeight (weightRow r) i) := by
  fin_cases i
  · exact h0
  · exact h1
  · exact bound_hold r
  · exact h2F.mul (bound_hold r)

theorem l_hold : (IB.point (interval C i).l).holds (coords C.lo i) := by
  fin_cases i <;> exact point_bound _
theorem u_hold : (IB.point (interval C i).h).holds (coords C.hi i) := by
  fin_cases i <;> exact point_bound _

theorem mid_hold :
    (middle C i).holds ((coords C.lo i+coords C.hi i)/2) := by
  rw [div_eq_mul_one_div]
  exact ((l_hold C i).add (u_hold C i)).mul hhalf

theorem width_hold : (widthAt C i).holds (enlargedWidth C.lo C.hi i) := by
  have v := (u_hold C i).sub (l_hold C i)
  unfold widthAt enlargedWidth
  dsimp only
  split
  · rw [show ∀ x : ℝ, x/2 = 1/2*x by intro x;ring]
    exact hhalf.mul v
  · rw [show ∀ x : ℝ, 3*x/4 = 3/4*x by intro x;ring]
    exact hQ.mul v

theorem speed_hold (p : 0 < (widthAt C i).l) :
    (speedAt r C i).holds (speed C.lo C.hi (weightRow r) i) :=
  (weight_hold r i).divPos (width_hold C i) p

theorem amp_hold (n : ℕ) : (ampLim n).holds ((n:ℝ)/100000) := by
  norm_num [ampLim,IB.holds,baseS,IB.point]
  constructor <;> linarith

theorem side_hold (n : ℕ) : (sideLim n).holds ((n:ℝ)/1000000) := by
  norm_num [sideLim,IB.holds,baseS,IB.point]
  constructor <;> linarith

theorem radial_bound (j : Index) : (radial j).holds (Grid.Line.rad (E j)) := hpowers h2T _

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A decidable sufficient condition for all four strict inequalities
putting the contracted image in the interior, and the lower clock bound. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def absolute (p : Grid.Model) (i : Index) := dyad |p.a i|
def center (p : Grid.Model) := dyad (p.a 0)
def tight (p : Grid.Model) := (dyad p.r).add (rest fun i => (absolute p i).mul (radial i))
def shifted (C : Cell) (p : Grid.Model) := (center p).sub (middle C 1)
def moved (C : Cell) (p : Grid.Model) :=
  (dyad p.r).add (rest fun i =>
    (mag ((dyad (p.a i)).sub (if i=2 then widthAt C 1 else IB.num 0))).mul (radial i))
def extent (p : Grid.Model) := (absolute p 0).add (tight p)
def lowerTime (p : Grid.Model) :=
  (center p).sub ((dyad p.r).add (rest (absolute p)))

def imageTest (r : Row) (C : Cell) (P : Output) : Bool :=
  let b := center P.a
  let e := tight P.a
  let d := shifted C P.a
  let f := moved C P.a
  decide (((ampLim r.lo).h < (b.sub e).l ∨ 0 < (d.sub f).l) ∧
    ((b.add e).h < (ampLim r.hi).l ∨ (d.add f).h < 0) ∧
    (extent P.s).h < (sideLim r.s).l ∧ (extent P.t).h < (sideLim r.t).l)

variable (C : Cell) (p : Grid.Model)

theorem tight_hold : (tight p).holds (Grid.tight p) :=
  (dyad_bound _).add (rest_bound fun i => (dyad_bound _).mul (radial_bound i))

theorem shifted_hold :
    (shifted C p).holds (value (p.a 0)-axisCenter C.lo C.hi) :=
  (dyad_bound _).sub (mid_hold C 1)

theorem moved_hold :
    (moved C p).holds (Grid.adjusted p (enlargedWidth C.lo C.hi 1)) := by
  apply (dyad_bound _).add
  apply rest_bound
  intro i
  apply IB.holds.mul _ (radial_bound i)
  apply mag_bound
  apply (dyad_bound _).sub
  split
  · exact width_hold _ _
  · exact h0

theorem extent_hold :
    (extent p).holds (|value (p.a 0)| + Grid.tight p) := by
  rw [← Grid.value_abs]
  exact (dyad_bound _).add (tight_hold p)

theorem lowerTime_hold : (lowerTime p).holds (low p) := by
  rw [low,Grid.Model.enclosure,Grid.value_sub,Grid.value_add,Grid.value_sum]
  exact (dyad_bound _).sub ((dyad_bound _).add (rest_bound fun i => dyad_bound _))

theorem interior {r : Row} (h : Good r) {P : Output} (ok : imageTest r C P = true) :
    InteriorChecks (r.band h) C.lo C.hi P.get := by
  simp only [imageTest,decide_eq_true_eq] at ok
  obtain ⟨l,u,s,t⟩ := ok
  have b := dyad_bound (P.a.a 0)
  have e := tight_hold P.a
  have d := shifted_hold C P.a
  have f := moved_hold C P.a
  refine ⟨?_,?_,ordered (extent_hold P.s) (side_hold r.s) s,ordered (extent_hold P.t) (side_hold r.t) t⟩
  · rcases l with x|x
    · exact .inl (ordered (amp_hold r.lo) (b.sub e) x)
    · exact .inr ((d.sub f).pos x)
  · rcases u with x|x
    · exact .inl (ordered (b.add e) (amp_hold r.hi) x)
    · exact .inr (ordered (d.add f) h0 x)

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Enclose the three weighted derivative row sums, including the
Cauchy contribution for the uniform error on a complex disc. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def widths (C : Cell) :=
  decide (0 < (widthAt C 0).l ∧ 0 < (widthAt C 1).l ∧ 0 < (widthAt C 2).l ∧ 0 < (widthAt C 3).l)

def derivTerm (r : Row) (C : Cell) (i : Index) :=
  let v := speedAt r C
  let e := E i
  threeH.mul ((((v 1).scale e.2.1).add ((v 2).scale e.2.2.1)).add ((v 3).scale e.2.2.2))

def cost (r : Row) (C : Cell) (p : Grid.Model) :=
  sum70 fun i => ((absolute p i).mul (radial i)).mul (derivTerm r C i)

def speedCap (r : Row) (C : Cell) :=
  let s := speedAt r C
  bigger (s 1) (bigger (s 2) (s 3))

def slopeBound (r : Row) (C : Cell) (p : Grid.Model) (i : Fin 4) :=
  ((cost r C p).add (((IB.num 3).mul (dyad p.r)).mul (speedCap r C))).divPos (weight r i)

def slopeCheck (r : Row) (C : Cell) (p : Grid.Model) (i : Fin 4) :=
  decide (0 < (weight r i).l ∧ (slopeBound r C p i).h < quota.l)

def derivative (r : Row) (C : Cell) (P : Output) :=
  widths C && slopeCheck r C P.a 1 && slopeCheck r C P.s 2 && slopeCheck r C P.t 3

variable {C : Cell} (r : Row) (w : widths C = true)

theorem widths_ok (h : widths C = true) (i : Fin 4) : 0 < (widthAt C i).l := by
  simp only [widths,decide_eq_true_eq] at h
  fin_cases i
  · exact h.1
  · exact h.2.1
  · exact h.2.2.1
  · exact h.2.2.2

include w
theorem deriv_hold (i : Index) :
    (derivTerm r C i).holds (3/2*((E i).2.1*speed C.lo C.hi (weightRow r) 1+
      (E i).2.2.1*speed C.lo C.hi (weightRow r) 2+(E i).2.2.2*speed C.lo C.hi (weightRow r) 3)) := by
  have v (j) := speed_hold r C j (widths_ok w j)
  exact hH.mul ((((v 1).scale _).add ((v 2).scale _)).add ((v 3).scale _))

theorem cost_hold (p : Grid.Model) :
    (cost r C p).holds (boxCost C.lo C.hi (weightRow r) p.a) :=
  bound70 fun i => ((dyad_bound _).mul (radial_bound i)).mul (deriv_hold r w i)

theorem cap_hold : (speedCap r C).holds (speedMax C.lo C.hi (weightRow r)) := by
  have v (j) := speed_hold r C j (widths_ok w j)
  exact bigger_bound (v 1) (bigger_bound (v 2) (v 3))

theorem slope_ok {p : Grid.Model} {i : Fin 4} (t : slopeCheck r C p i = true) :
    boxBound C.lo C.hi (weightRow r) p i < 0.999999 := by
  simp only [slopeCheck,decide_eq_true_eq] at t
  have a := (cost_hold r w p).add ((h3.mul (dyad_bound p.r)).mul (cap_hold r w))
  exact ordered (a.divPos (weight_hold r i) t.1) hquota t.2

omit w in
theorem derivative_ok {P : Output} (t : derivative r C P = true) :
    ∀ i, i ≠ 0 → boxBound C.lo C.hi (weightRow r) (P.get i) i < 0.999999 := by
  simp only [derivative,Bool.and_eq_true] at t
  obtain ⟨⟨⟨a,b⟩,s⟩,u⟩ := t
  intro i ne
  fin_cases i
  · exact False.elim (ne rfl)
  · exact slope_ok r a b
  · exact slope_ok r a s
  · exact slope_ok r a u

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Evaluate both time polynomials at the common lower corner and
bound their difference including the two residual radii. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def corner (C D : Cell) (i : Fin 4) :=
  bigger (IB.point (interval C i).l) (IB.point (interval D i).l)
def atCorner (C D : Cell) (i : Fin 4) :=
  ((corner C D i).sub (middle C i)).divPos (widthAt C i)
def monom (x : Fin 4 → IB) (e : Grid.Power) :=
  (((power (x 0) e.1).mul (power (x 1) e.2.1)).mul (power (x 2) e.2.2.1)).mul
    (power (x 3) e.2.2.2)
def estimate (C D : Cell) (t : Grid.Model) :=
  sum70 fun i => (dyad (t.a i)).mul (monom (atCorner C D) (E i))

def precedes (C D : Cell) := decide (C.beta.l ≤ D.beta.h ∧ C.amp.l ≤ D.amp.h ∧
  C.s.l ≤ D.s.h ∧ C.t.l ≤ D.t.h)

def clockTest (C D : Cell) (t u : Grid.Model) :=
  let v := mag ((estimate C D t).sub (estimate D C u))
  decide (((v.add (dyad t.r)).add (dyad u.r)).h < slack.l)

variable {C D : Cell} {t u : Grid.Model}

theorem precedes_ok (h : C.lo ≤ D.hi) : precedes C D = true := by
  simp only [precedes,decide_eq_true_eq]
  have p {a b : ℤ} (m : (a:ℝ)/baseS ≤ (b:ℝ)/baseS) : a ≤ b := by
    exact_mod_cast (div_le_div_iff_of_pos_right ib_zero).mp m
  exact ⟨p h.1,p h.2.1,p h.2.2.1,p h.2.2.2⟩

theorem corner_hold (C D : Cell) (i : Fin 4) :
    (corner C D i).holds (coords (C.lo ⊔ D.lo) i) := by
  have e : coords (C.lo ⊔ D.lo) i = max (coords C.lo i) (coords D.lo i) := by
    fin_cases i <;> rfl
  rw [e]
  exact bigger_bound (l_hold C i) (l_hold D i)

noncomputable def normed (C D : Cell) (i : Fin 4) :=
  (coords (C.lo ⊔ D.lo) i-(coords C.lo i+coords C.hi i)/2)/enlargedWidth C.lo C.hi i

theorem atCorner_hold (w : widths C = true) (D : Cell) (i : Fin 4) :
    (atCorner C D i).holds (normed C D i) :=
  ((corner_hold C D i).sub (mid_hold C i)).divPos (width_hold C i) (widths_ok w i)

noncomputable def evalAt (x : Fin 4 → ℝ) (e : Grid.Power) :=
  x 0 ^ e.1 * x 1 ^ e.2.1 * x 2 ^ e.2.2.1 * x 3 ^ e.2.2.2

theorem monom_hold {x : Fin 4 → IB} {v : Fin 4 → ℝ} (h : ∀ i, (x i).holds (v i))
    (e : Grid.Power) : (monom x e).holds (evalAt v e) :=
  (((hpowers (h 0) _).mul (hpowers (h 1) _)).mul (hpowers (h 2) _)).mul (hpowers (h 3) _)

theorem corner_clock (w : widths C = true) (D : Cell) (t : Grid.Model) :
    (estimate C D t).holds (clock C.lo C.hi t.a (C.lo ⊔ D.lo)) := by
  have eq : Grid.eval t.a (Grid.weights (zeta C.lo C.hi (C.lo ⊔ D.lo))) =
      ((∑ i, value (t.a i)*evalAt (normed C D) (E i) : ℝ):ℂ) := by
    simp only [Grid.eval,Grid.weights,Grid.monomial,zeta,evalAt,normed,
      Complex.ofReal_sum,Complex.ofReal_mul,Complex.ofReal_pow]
  rw [clock,eq,Complex.ofReal_re]
  exact bound70 fun i => (dyad_bound _).mul (monom_hold (atCorner_hold w D) _)

theorem clock_ok (w : widths C = true) (q : widths D = true) (h : clockTest C D t u = true) :
    let a := C.lo ⊔ D.lo
    |clock C.lo C.hi t.a a-clock D.lo D.hi u.a a| + value t.r + value u.r < 0.00191 := by
  have e := corner_clock q C u
  rw [sup_comm] at e
  have m := mag_bound ((corner_clock w D t).sub e)
  exact ordered ((m.add (dyad_bound t.r)).add (dyad_bound u.r)) hslack (of_decide_eq_true h)

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A row's four output models per cell. Narrow rational bounds use
integer endpoints only. Neighbors are detected directly from the boxes. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def model (radius : ℤ) (a : Array ℤ) : Grid.Model :=
  ⟨fun i => (a[i.val]?).getD 0,radius⟩

structure Record where
  cell : Cell
  time : Grid.Model
  a : Grid.Model
  s : Grid.Model
  t : Grid.Model

def Record.out (x : Record) : Output := ⟨x.a,x.s,x.t,x.a⟩

def sameInterval (a b : IB) := decide (a.l = b.l ∧ a.h = b.h)
def same (a b : Cell) :=
  sameInterval a.beta b.beta && sameInterval a.amp b.amp && sameInterval a.s b.s && sameInterval a.t b.t

def coversList (r : Row) (xs : List Record) :=
  (Plans.core r).every (fun C => xs.any fun x => same x.cell C) (rootAt r (mainStrip r))

def accepted (r : Row) (x : Record) : Bool :=
  imageTest r x.cell x.out && derivative r x.cell x.out &&
    decide (one.h < (lowerTime x.time).l ∧ 0 < x.time.r)

def overlap (x y : Record) := precedes x.cell y.cell && precedes y.cell x.cell
def agree (x y : Record) := !overlap x y || clockTest x.cell y.cell x.time y.time

def pairs : List Record → Bool
  | [] => true
  | a :: xs => xs.all (agree a) && pairs xs

def rowCheck (r : Row) (xs : List Record) := coversList r xs && xs.all (accepted r) && pairs xs

variable {C D : Cell} {r : Row} {xs : List Record} {x y : Record}

theorem sameInterval_eq {a b : IB} (v : sameInterval a b = true) : a = b := by
  simp only [sameInterval,decide_eq_true_eq] at v
  cases a; cases b
  simp_all

theorem same_eq (h : same C D = true) : C = D := by
  simp only [same,Bool.and_eq_true] at h
  obtain ⟨⟨⟨a,b⟩,c⟩,d⟩ := h
  have x := sameInterval_eq a
  have y := sameInterval_eq b
  have z := sameInterval_eq c
  have t := sameInterval_eq d
  cases C; cases D
  simp_all

theorem find_record (p : rowCheck r xs = true) (c : C ∈ coreBoxes r) :
    ∃ x ∈ xs, x.cell = C := by
  simp only [rowCheck,Bool.and_eq_true,coversList] at p
  obtain ⟨x,a,b⟩ := List.any_eq_true.mp (Tree.each p.1.1 c)
  exact ⟨x,a,same_eq b⟩

theorem pairs_sound (m : pairs xs = true) (a : x ∈ xs) (b : y ∈ xs) (n : x.cell ≠ y.cell) :
    agree x y = true ∨ agree y x = true := by
  induction xs with
  | nil => cases a
  | cons c xs ih =>
    rw [pairs,Bool.and_eq_true] at m
    rcases List.mem_cons.mp a with rfl|xa
    · rcases List.mem_cons.mp b with rfl|b
      · exact False.elim (n rfl)
      · exact Or.inl (List.all_eq_true.mp m.1 _ b)
    · rcases List.mem_cons.mp b with rfl|yb
      · exact Or.inr (List.all_eq_true.mp m.1 _ xa)
      · exact ih m.2 xa yb

def Aligned (x y : Record) :=
  let v := x.cell.lo ⊔ y.cell.lo
  |clock x.cell.lo x.cell.hi x.time.a v-clock y.cell.lo y.cell.hi y.time.a v| +
    value x.time.r + value y.time.r < 0.00191

theorem agree_ok (v : agree x y = true) (wx : widths x.cell = true) (wy : widths y.cell = true)
    (a : x.cell.lo ≤ y.cell.hi) (b : y.cell.lo ≤ x.cell.hi) : Aligned x y := by
  have t : overlap x y = true := Bool.and_eq_true _ _ |>.mpr ⟨precedes_ok a,precedes_ok b⟩
  rw [agree,t,Bool.not_true,Bool.false_or] at v
  exact clock_ok wx wy v

theorem aligned (p : rowCheck r xs = true) (a : x ∈ xs) (b : y ∈ xs) (n : x.cell ≠ y.cell)
    (u : x.cell.lo ≤ y.cell.hi) (v : y.cell.lo ≤ x.cell.hi) : Aligned x y := by
  simp only [rowCheck,Bool.and_eq_true] at p
  have positive (z) (w : z ∈ xs) : widths z.cell = true := by
    have e := List.all_eq_true.mp p.1.2 z w
    simp only [accepted,derivative,Bool.and_eq_true] at e
    exact e.1.2.1.1.1
  have wx := positive x a
  have wy := positive y b
  rcases pairs_sound p.2 a b n with f|f
  · exact agree_ok f wx wy u v
  have e := agree_ok f wy wx v u
  unfold Aligned at e ⊢
  dsimp only at e ⊢
  rwa [sup_comm,abs_sub_comm,add_right_comm] at e

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.dyad_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.bigger_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.mag_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.bound70
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.rest_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.weight_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.mid_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.width_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.speed_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.radial_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.moved_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.lowerTime_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.interior
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.widths_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.deriv_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.cost_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.slope_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.derivative_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.precedes_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.corner_clock
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.clock_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.find_record
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.pairs_sound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.aligned
```

### File `AASOutputs`

```lean
/-
AAS, lower interval. Linking the 41 rows of 585 concrete output records.
By @0thomas with Codex (GPT-6). Companion to desk #17917.
Only the reduced statement is proved for the entire lower interval.
The final theorem requires validation of polynomial transport to the
recorded outputs and the remaining noncontracting return certificates.
-/
import AASRecords0
import AASRecords1
import AASRecords2
import AASRecords3
import AASRecords4
import AASRecords5
import AASRecords6
import AASRecords7

set_option format.width 180

/-! The numerical values of the last step are fixed. To conclude it
suffices to validate the polynomial transport to those values on each box. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Comparison.Analytic Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

structure Transport (d : Record) where
  m : ℝ
  M : ℝ
  a : ℝ
  r : ℝ
  c : CVec → Comparison.Chart
  x : CVec → CVec
  A : CVec → Set CVec
  B : CVec → Set CVec
  steps : List (CVec → ℂ)
  w : Vec
  k : Vec
  Y : Fin 4 → CVec → CVec → ℂ
  radius : r = value d.time.r
  slope : 0 < m
  second : 0 ≤ M
  initial : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  chart : ∀ i, algebraic (fun z => pack (c z) 1 i)
  input : ∀ i, algebraic (fun z => x z i)
  init : ∀ z ∈ polydisc, x z ∈ A z
  path : Schedule c A steps B
  tube : ∀ z ∈ polydisc, ∀ v ∈ B z, TimeTube (c z) v r M w k
  value_at : ∀ z ∈ polydisc, ∀ v ∈ B z, ‖(c z).field v 1‖ ≤ a
  center : ∀ z ∈ polydisc, ∀ v ∈ B z, ((c z).accel v 1).re ≤ -m
  guard : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec, (∀ j, ‖y j-v j‖ ≤ r*w j) →
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube (c z) y ρ M w k ∧ ((c z).accel y 1).re + ρ*M < 0
  formula : ∀ i, i ≠ 0 → Grid.Expression (expanded r B w) fullVars (fun u => Y i u.1 u.2)
  model : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → ∀ i, i ≠ 0 → Grid.Encloses (d.out.get i) z (Y i z y)
  real : ∀ v ∈ live (Icc d.cell.lo d.cell.hi), let z := zeta d.cell.lo d.cell.hi v
    ∃ units : Units, c z = units.chart v.1 ∧ x z = units.coord v.1 (startAt v) ∧
      Stamps z steps (clock d.cell.lo d.cell.hi d.time.a v) ∧ ∀ y : State, ∀ i : Fin 4, i ≠ 0 →
        coords (0,read v.1 y) i = (Y i z (units.coord v.1 y)).re

variable {r : Row} {xs : List Record} {d : Record}

theorem accepted.time (p : accepted r d = true) : 1 < low d.time ∧ 0 < value d.time.r := by
  simp only [accepted,Bool.and_eq_true,decide_eq_true_eq] at p
  exact ⟨ordered h1 (lowerTime_hold _) p.2.1,div_pos (by exact_mod_cast p.2.2) Grid.scale_real⟩

def Transport.travel (x : Transport d) (p : accepted r d = true) : Travel :=
  ⟨d.time,d.out,x.m,x.M,x.a,x.r,x.c,x.x,x.A,x.B,x.steps,x.w,x.k,
    zero_lt_one.trans (accepted.time p).1,x.radius,x.radius.symm ▸ (accepted.time p).2,
    x.slope,x.second,x.initial,x.strict,x.room,x.init,x.path,x.tube,x.value_at,x.center⟩

def Transport.inner (x : Transport d) (h : Good r) (p : accepted r d = true) :
    Inner d.cell (r.band h) (weightRow r) :=
  ⟨x.travel p,x.Y,(accepted.time p).1,x.chart,x.input,x.guard,x.formula,x.model,
    derivative_ok r (Bool.and_eq_true _ _ |>.mp ((Bool.and_eq_true _ _).mp p).1).2,
    interior _ h (Bool.and_eq_true _ _ |>.mp ((Bool.and_eq_true _ _).mp p).1).1,x.real⟩

def Recorded (xs : List Record) := ∀ d ∈ xs, Nonempty (Transport d)

theorem selected (h : Good r) (p : rowCheck r xs = true) (cert : Recorded xs)
    (C : coreBoxes r) :
    ∃ f : Inner C.val (r.band h) (weightRow r), ∃ x ∈ xs, x.cell = C.val ∧ x.time = f.T := by
  obtain ⟨C,hC⟩ := C
  obtain ⟨x,m,e⟩ := find_record p hC
  subst C
  obtain ⟨u⟩ := cert x m
  simp only [rowCheck,Bool.and_eq_true] at p
  exact ⟨u.inner h (List.all_eq_true.mp p.1.2 x m),x,m,rfl,rfl⟩

theorem record_reduction (h : Good r) (p : rowCheck r xs = true) (cert : Recorded xs) :
    Nonempty (RowData r h) := by
  choose f data using selected h p cert
  refine ⟨⟨f,?_⟩⟩
  intro C D ne a b
  obtain ⟨x,hx,ex,tx⟩ := data C
  obtain ⟨y,hy,ey,ty⟩ := data D
  have n : x.cell ≠ y.cell := fun eq => ne (Subtype.ext (ex.symm.trans (eq.trans ey)))
  have c := aligned p hx hy n (by rw [ex,ey]; exact a) (by rw [ex,ey]; exact b)
  unfold Aligned at c
  rw [ex,ey,tx,ty] at c
  exact c

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A collection of concrete output records with a verified row key,
including the sorted sequence of parameter bands. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

abbrev Collection := List (Row × List Record)

def allRows (t : Collection) : Bool := t.all fun d => rowCheck d.1 d.2

theorem consRows {r : Row} {xs : List Record} {t : Collection}
    (h : rowCheck r xs = true) (q : allRows t = true) :
    allRows ((r,xs)::t) = true := by
  simp only [allRows,List.all_cons,h,Bool.true_and]
  exact q

def Transports (t : Collection) := ∀ d ∈ t, Recorded d.2

structure Pending (t : Collection) : Prop where
  starts : Entries
  links : Transfers
  core : Transports t
  outer : ∀ r ∈ rows, ∀ h : Good r, Outer r (r.band h)

theorem Pending.certificates {t : Collection} (d : Pending t)
    (keys : t.map Prod.fst = rows) (verified : allRows t = true) : LocalCertificates := by
  refine ⟨d.starts,d.links,?_,d.outer⟩
  intro r hr h
  rw [←keys,List.mem_map] at hr
  obtain ⟨⟨r',xs⟩,m,k⟩ := hr
  change r' = r at k
  subst r'
  exact record_reduction h (List.all_eq_true.mp verified _ m) (d.core _ m)

theorem Pending.events {t : Collection} (d : Pending t)
    (keys : t.map Prod.fst = rows) (verified : allRows t = true) : LocalEvents :=
  (d.certificates keys verified).events

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak.Exclusion.FinalCheck.Data
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192
def exports : Collection :=
  [(row0,outputs0),
   (row1,outputs1),
   (row2,outputs2),
   (row3,outputs3),
   (row4,outputs4),
   (row5,outputs5),
   (row6,outputs6),
   (row7,outputs7),
   (row8,outputs8),
   (row9,outputs9),
   (row10,outputs10),
   (row11,outputs11),
   (row12,outputs12),
   (row13,outputs13),
   (row14,outputs14),
   (row15,outputs15),
   (row16,outputs16),
   (row17,outputs17),
   (row18,outputs18),
   (row19,outputs19),
   (row20,outputs20),
   (row21,outputs21),
   (row22,outputs22),
   (row23,outputs23),
   (row24,outputs24),
   (row25,outputs25),
   (row26,outputs26),
   (row27,outputs27),
   (row28,outputs28),
   (row29,outputs29),
   (row30,outputs30),
   (row31,outputs31),
   (row32,outputs32),
   (row33,outputs33),
   (row34,outputs34),
   (row35,outputs35),
   (row36,outputs36),
   (row37,outputs37),
   (row38,outputs38),
   (row39,outputs39),
   (row40,outputs40)]

theorem keys : exports.map Prod.fst = rows := by rfl

theorem verified : allRows exports = true := by
  exact (consRows checked0
    (consRows checked1
    (consRows checked2
    (consRows checked3
    (consRows checked4
    (consRows checked5
    (consRows checked6
    (consRows checked7
    (consRows checked8
    (consRows checked9
    (consRows checked10
    (consRows checked11
    (consRows checked12
    (consRows checked13
    (consRows checked14
    (consRows checked15
    (consRows checked16
    (consRows checked17
    (consRows checked18
    (consRows checked19
    (consRows checked20
    (consRows checked21
    (consRows checked22
    (consRows checked23
    (consRows checked24
    (consRows checked25
    (consRows checked26
    (consRows checked27
    (consRows checked28
    (consRows checked29
    (consRows checked30
    (consRows checked31
    (consRows checked32
    (consRows checked33
    (consRows checked34
    (consRows checked35
    (consRows checked36
    (consRows checked37
    (consRows checked38
    (consRows checked39
    (consRows checked40 rfl)))))))))))))))))))))))))))))))))))))))))

theorem events (v : Pending exports) : LocalEvents := v.events keys verified

end AGlob.Basin.Peak.Exclusion.FinalCheck.Data

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_transports (d : Pending Data.exports) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_events (Data.events d)
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Data.keys
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Data.verified
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Data.events
#print axioms AGlob.Basin.Peak.wide_of_transports
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.accepted.time
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Transport.inner
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.selected
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.record_reduction
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.consRows
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Pending.certificates
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Pending.events
```

### File `AASCharts`

```lean
/-
AAS, lower interval. Checking the four charts, parameters and domains.
By @0thomas with Codex (GPT-6). Companion to desk #17917.
Both the real and complex rational formulas are made explicit.
The admissibility and coverage checks include all retained leaves.
-/
import AASLocalTests

set_option format.width 180

/-! The peak input identities of field.hpp. Scaled coordinates remain
algebraically regular as a positive peak approaches the equilibrium. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def baseV (b : ℝ) := qw b/b

def peakStart (b : ℝ) (u : Coord) : Pt :=
  let a := u.1
  let z := 1-(offS b a+u.2.1)
  let w := 1-(offT b a+u.2.2)*(baseV b+a)
  ![(dd+qw b+(qw b+a)*z-gg*(pw b*w))/(gg*(baseV b+a*w)),1,z,w]

def plainStart (b : ℝ) (u : Coord) : Pt :=
  let a := u.1
  let z := 1-(offS b a+u.2.1)
  let w := 1-(offT b a+u.2.2)*(baseV b+a)
  let A := qw b+a*z
  let B := baseV b+a*w
  ![((dd+A)*(qw b+a))/(gg*B),qw b+a,A,B]

variable {b : ℝ} {u : Coord}

theorem source_balance (hb : 0 < b) : qw b+shiftQ b = baseV b := by
  rw [shiftQ,sub_mul,one_mul,mul_div_cancel₀ _ hb.ne',baseV]
  ring

theorem balance (hb : 0 < b) : gg*pw b*baseV b = (dd+qw b)*qw b := by
  rw [baseV,pq_rel hb.le,mul_comm b,mul_assoc,mul_div_cancel₀ _ hb.ne']

theorem peak_w (hb : 0 < b) (u : Coord) :
    W b u = baseV b+u.1*(1-(offT b u.1+u.2.2)*(baseV b+u.1)) := by
  rw [W,Y,add_right_comm,source_balance hb]
  ring

theorem plain_input (hb : 0 < b) (u : Coord) :
    Units.plain.coord b (put b u) = liftPt (plainStart b u) := by
  simp only [Units.coord,put,Entry.encode_restore,plainStart,X,Z,Y,peak_w hb]

theorem scale_peak_x (hb : 0 < b) (ha : 0 < u.1) (hw : 0 < W b u) :
    (X b u-pw b)/u.1 = peakStart b u 0 := by
  let z := 1-(offS b u.1+u.2.1)
  let w := 1-(offT b u.1+u.2.2)*(baseV b+u.1)
  have e : W b u = baseV b+u.1*w := peak_w hb u
  change ((dd+(qw b+u.1*z))*(qw b+u.1)/(gg*W b u)-pw b)/u.1 =
    (dd+qw b+(qw b+u.1)*z-gg*(pw b*w))/(gg*(baseV b+u.1*w))
  rw [←e]
  have g := gg_pos
  field_simp
  rw [e]
  linear_combination -(balance hb)

theorem centered_input (hb : 0 < b) (ha : 0 < u.1) (hw : 0 < W b u) :
    (Units.centered u.1 ha).coord b (put b u) = liftPt (peakStart b u) := by
  rw [Units.coord,put,Entry.encode_restore]
  congr 1
  funext i
  fin_cases i
  · change (X b u-(pw b+u.1*0))/u.1 = peakStart b u 0
    rw [mul_zero,add_zero,scale_peak_x hb ha hw]
  · simp [unshift,shift,peakStart,Y,ha.ne']
  · simp [unshift,shift,peakStart,Z,mul_div_cancel_left₀ _ ha.ne']
  · simp [unshift,shift,peakStart,peak_w hb,baseV,mul_div_cancel_left₀ _ ha.ne']

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The remaining two input charts. The minimum formula avoids
dividing a small difference by the amplitude in the numerical checker. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def crossStart (b r s t : ℝ) : Pt := ![r,1/8,s,(1/8+shiftQ b)*t]

def minimumStart (b r s t : ℝ) : Pt :=
  let v := baseV b
  let a := (qw b-0.09)*r
  let L := v-a
  let z := s-1
  let w := t*L-1
  let u := ((1-shiftQ b/L)*z-((1-b)*(dd+qw b))/L-gg*(pw b*t))/(gg*(1+a*t))
  ![u,-1,z,w]

variable {b r s t : ℝ} {x : Pt}

theorem phys_encoded (h : 0 < b) (x : Pt) :
    Entry.encode (physical b x) = Entry.state b x := by
  rw [← Entry.restore_state h,Entry.encode_restore]

theorem cross_input (h : 0 < b) (v : AtUp b x r s t) :
    Units.plain.coord b (physical b x) = liftPt (crossStart b r s t) := by
  simp only [Units.coord,phys_encoded h,Entry.state,crossStart,v.1,v.2.1,v.2.2.1,v.2.2.2]

theorem nonneg_shift (h : b ∈ Ioc (0:ℝ) 1) : 0 ≤ shiftQ b :=
  mul_nonneg (sub_nonneg.mpr h.2) (div_pos (qw_pos h.1 h.2) h.1).le

theorem minimum_w (h : b ∈ Ioc (0:ℝ) 1) (p : TroughPoint b x) : 0 < physW b x := by
  obtain ⟨floor,lt,_,_,_,a,ha,_,_,d,hd,_,_,val,_⟩ := p
  have hp : 0.09 < qw b := floor.trans (mul_lt_of_lt_one_right (qw_pos h.1 h.2) lt)
  have pa := mul_pos (sub_pos.mpr hp) ha.1
  rw [val]
  exact mul_pos (add_pos_of_pos_of_nonneg (lt_trans (by norm_num) floor) (nonneg_shift h))
    (add_pos_of_pos_of_nonneg zero_lt_one (mul_nonneg pa.le hd.1))

theorem min_identity {g d p q h v a u z t : ℝ}
    (gp : 0 < g) (ap : 0 < a) (l : 0 < v-a) (w : 0 < 1+a*t)
    (balance : g*p*v = (d+q)*q) (rel : g*p = b*(d+q)) (shift : q+h = v)
    (stat : g*u*((v-a)*(1+a*t)) = (d+(q+a*z))*(q-a)) :
    (u-p)/a = ((1-h/(v-a))*z-((1-b)*(d+q))/(v-a)-g*(p*t))/(g*(1+a*t)) := by
  have e : g*u*((v-a)*(1+a*t))-g*p*((v-a)*(1+a*t)) =
      a*((v-a-h)*z-(1-b)*(d+q)-(v-a)*g*(p*t)) := by
    linear_combination stat - balance + a*rel + a*z*shift
  field_simp
  linear_combination e

theorem min_input (h : b ∈ Ioc (0:ℝ) 1) (p : TroughPoint b x) (q : AtMin b x r s t) :
    (Units.centered _ q.1).coord b (physical b x) = liftPt (minimumStart b r s t) := by
  let a := (qw b-0.09)*r
  have pa : 0 < a := q.1
  have y : qw b*x 1 = qw b-a := q.2.1
  have z : qw b*x 2 = qw b+a*(s-1) := q.2.2.1
  have e : qw b*x 1+shiftQ b = baseV b-a := by
    rw [y,sub_add_eq_add_sub,source_balance h.1]
  have w : physW b x = (baseV b-a)*(1+a*t) := by rw [←e];exact q.2.2.2.1
  have pl : 0 < baseV b-a := by
    rw [←e]
    exact add_pos_of_pos_of_nonneg (lt_trans (by norm_num) p.1) (nonneg_shift h)
  have pt : 0 < 1+a*t := pos_of_mul_pos_right (w ▸ minimum_w h p) pl.le
  have stat := q.2.2.2.2
  rw [w,y,z] at stat
  have u := min_identity gg_pos pa pl pt (balance h.1) (pq_rel h.1.le) (source_balance h.1) stat
  rw [Units.coord,phys_encoded h.1]
  congr 1
  funext i
  fin_cases i
  · change (Uc b x-(pw b+a*0))/a = minimumStart b r s t 0
    rw [mul_zero,add_zero]
    exact u
  · change (qw b*x 1-(qw b+a*0))/a = -1
    rw [y]
    field_simp
    ring
  · change (qw b*x 2-(qw b+a*0))/a = s-1
    rw [z,mul_zero,add_zero,add_sub_cancel_left,mul_div_cancel_left₀ _ pa.ne']
  · change (physW b x-(baseV b+a*0))/a = t*(baseV b-a)-1
    rw [w]
    field_simp
    ring

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The real output formulas used by the integer program agree exactly
with the peak section coordinates. The identities also hold at zero arguments
under Lean's convention for division. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def plainRead (b : ℝ) (x : Pt) : Coord :=
  let a := x 1-qw b
  let s := (x 1-x 2)*a⁻¹
  let t := ((x 1+shiftQ b-x 3)*a⁻¹)/(x 1+shiftQ b)
  (a,s-offS b a,t-offT b a)

def scaledRead (b m : ℝ) (x : Pt) : Coord :=
  let a := m*x 1
  let s := (x 1-x 2)*(x 1)⁻¹
  let t := ((x 1-x 3)*(x 1)⁻¹)/(baseV b+a)
  (a,s-offS b a,t-offT b a)

theorem basic_read (b : ℝ) (y : State) : plainRead b (Entry.encode y) = read b y := by
  simp only [plainRead,read,amp,← div_eq_mul_inv]
  rw [div_mul_eq_div_div]

variable {b m : ℝ}

theorem exact_shift_read (bp : 0 < b) (p : 0 < m) (x : Pt) :
    scaledRead b m x = plainRead b (shift b m x) := by
  have e : qw b+m*x 1+shiftQ b = baseV b+m*x 1 := by
    rw [add_right_comm,source_balance bp]
  have s : qw b+m*x 1-(qw b+m*x 2) = m*(x 1-x 2) := by ring
  have t : baseV b+m*x 1-(baseV b+m*x 3) = m*(x 1-x 3) := by ring
  simp only [plainRead,scaledRead,shift,Matrix.cons_val_one,Matrix.cons_val,
    Matrix.cons_val_zero,add_sub_cancel_left,←div_eq_mul_inv]
  rw [e,←baseV,t,mul_div_mul_left _ _ p.ne',s,mul_div_mul_left _ _ p.ne']

theorem exact_read (bp : 0 < b) (p : 0 < m) (y : State) :
    scaledRead b m (unshift b m (Entry.encode y)) = read b y := by
  rw [exact_shift_read bp p,unshift_inv p.ne',basic_read]

theorem exact_ratio (b m : ℝ) (y : State) :
    unshift b m (Entry.encode y) 1 = (read b y).1/m := by
  simp [unshift,shift,read,amp]

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Complex rational readout, with amplitude ratio in slot zero. At each
real physical state this is exactly the required real-coordinate function. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def cquad (x : ℂ) (a b c : ℝ) : ℂ := a+x*(b+x*c)

def cS (b a : ℂ) :=
  let x := (100*b-88)/12
  let y := 2*a/(a+2)
  (cquad x 52501590 (-6169842) 130873 +
    y*(cquad x 9369718 5341731 707284 +
    y*(cquad x 585474 (-1674239) (-1518183) +
    y*cquad x 1424701 (-770773) 1298672)))/100000000

def cT (b a : ℂ) :=
  let x := (100*b-88)/12
  let y := 2*a/(a+2)
  (cquad x 3001448 292770 (-45058) +
    y*(cquad x (-338050) (-290407) 976 +
    y*(cquad x (-125335) 79261 128666 +
    y*cquad x (-75482) 56548 (-122642))))/100000000

@[simp] theorem cS_real (b a : ℝ) : cS b a = (offS b a : ℂ) := by
  simp [cS,cquad,offS,quad]
@[simp] theorem cT_real (b a : ℝ) : cT b a = (offT b a : ℂ) := by
  simp [cT,cquad,offT,quad]

def plainOut (b q h σ : ℂ) (x : CVec) : CVec :=
  let a := x 1-q
  let s := (x 1-x 2)*a⁻¹
  let t := ((x 1+h-x 3)*a⁻¹)/(x 1+h)
  ![a/σ,a,s-cS b a,t-cT b a]

def centeredOut (b v m : ℂ) (x : CVec) : CVec :=
  let a := m*x 1
  let s := (x 1-x 2)*(x 1)⁻¹
  let t := ((x 1-x 3)*(x 1)⁻¹)/(v+a)
  ![x 1,a,s-cS b a,t-cT b a]

def writeOut (u : Coord) (r : ℝ) : CVec := liftPt ![(u.1/r),u.1,u.2.1,u.2.2]

theorem plainOut_cast (b σ : ℝ) (x : Pt) :
    plainOut b (qw b) (shiftQ b) σ (liftPt x) = writeOut (plainRead b x) σ := by
  have s := cS_real b (x 1-qw b)
  have t := cT_real b (x 1-qw b)
  push_cast at s t
  funext i
  fin_cases i <;> simp [plainOut,writeOut,liftPt,plainRead,s,t]

theorem centeredOut_cast (b m : ℝ) (x : Pt) :
    centeredOut b (baseV b) m (liftPt x) = liftPt
      ![x 1,(scaledRead b m x).1,(scaledRead b m x).2.1,(scaledRead b m x).2.2] := by
  have s := cS_real b (m*x 1)
  have t := cT_real b (m*x 1)
  push_cast at s t
  funext i
  fin_cases i <;> simp [centeredOut,liftPt,scaledRead,s,t]

theorem plain_exact (b σ : ℝ) (y : State) :
    plainOut b (qw b) (shiftQ b) σ (Units.plain.coord b y) = writeOut (read b y) σ := by
  rw [Units.coord,plainOut_cast,basic_read]

theorem centered_exact {b m : ℝ} (bp : 0 < b) (p : 0 < m) (y : State) :
    centeredOut b (baseV b) m ((Units.centered m p).coord b y) = writeOut (read b y) m := by
  rw [Units.coord,centeredOut_cast,exact_read bp p,exact_ratio]
  rfl

theorem readAt (b σ : ℝ) (y : State) (i : Fin 4) (n : i ≠ 0) :
    coords (0,read b y) i = (writeOut (read b y) σ i).re := by
  fin_cases i <;> simp_all [coords,writeOut,liftPt]

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The equilibrium and field in the two complex charts have the
required real restrictions, including the factor in front of the quadratic term. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

noncomputable section

def cDen (b : ℂ) := (gg:ℂ)*mm + gg*(1+(kk:ℂ))*b + b*b
def cV (b : ℂ) := ((gg:ℂ)-dd*b)/cDen b
def cQ (b : ℂ) := b*cV b
def cH (b : ℂ) := (1-b)*cV b
def cP (b : ℂ) := (gg:ℂ)⁻¹*(b*(dd+cQ b))
def cA (b r : ℂ) := (cQ b-9/100)*r
def flatChart (b : ℂ) : Comparison.Chart :=
  ⟨dd,ee,ff,gg,kk,mm,0,0,0,cH b,1,1⟩
def centerChart (b m : ℂ) : Comparison.Chart :=
  ⟨dd,ee,ff,gg,kk,mm,cP b,cQ b,cV b,0,0,m⟩

variable {b : ℝ} (bp : 0 < b)
include bp

theorem V_cast : cV b = (baseV b:ℂ) := by
  have v : baseV b = (gg-dd*b)/lw b := by
    rw [baseV,qw,mul_div_assoc,mul_div_cancel_left₀ _ bp.ne']
  simp [cV,cDen,v,lw]

theorem Q_cast : cQ b = (qw b:ℂ) := by
  rw [cQ,V_cast bp,←Complex.ofReal_mul,baseV,mul_div_cancel₀ _ bp.ne']

theorem H_cast : cH b = (shiftQ b:ℂ) := by
  simp [cH,V_cast bp,baseV,shiftQ]

theorem P_cast : cP b = (pw b:ℂ) := by
  rw [cP,Q_cast bp,←Complex.ofReal_add,←Complex.ofReal_mul,←Complex.ofReal_inv,
    ←Complex.ofReal_mul,←pq_rel bp.le,inv_mul_cancel_left₀ gg_pos.ne']

theorem A_cast (r : ℝ) : cA b r = (((qw b-0.09)*r:ℝ):ℂ) := by
  norm_num [cA,Q_cast bp]

theorem chart_flat : flatChart b = Units.plain.chart b := by
  rw [flatChart,H_cast bp]
  rfl

theorem chart_center {a : ℝ} (p : 0 < a) :
    centerChart b a = (Units.centered a p).chart b := by
  rw [centerChart,V_cast bp,Q_cast bp,P_cast bp]
  simp [Units.chart,scaledChart,baseV]

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Exact restrictions of all four complex input formulas, including
the regular expression for the minimum chart. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def cPeak (scaled : Bool) (b a s t : ℂ) : CVec :=
  let v := cV b
  let p := cP b
  let q := cQ b
  let z := 1-(cS b a+s)
  let w := 1-(cT b a+t)*(v+a)
  let y := q+a
  if scaled then
    ![((dd:ℂ)+q+y*z-gg*(p*w))/(gg*(v+a*w)),1,z,w]
  else
    let A := q+a*z
    let B := v+a*w
    ![(((dd:ℂ)+A)*y)/(gg*B),y,A,B]

def cMinimum (b r s t : ℂ) : CVec :=
  let a := cA b r
  let q := cQ b
  let h := cH b
  let L := cV b-a
  let z := s-1
  let w := t*L-1
  let u := ((1-h/L)*z-((1-b)*(dd+q))/L-gg*(cP b*t))/(gg*(1+a*t))
  ![u,-1,z,w]

def cUp (b r s t : ℂ) : CVec := ![r,1/8,s,(1/8+cH b)*t]

variable {b : ℝ} {u : Coord} {r s t : ℝ} {x : Pt}

theorem flat_peak (bp : 0 < b) (u : Coord) :
    cPeak false b u.1 u.2.1 u.2.2 = Units.plain.coord b (put b u) := by
  rw [plain_input bp]
  funext i
  fin_cases i <;> simp [cPeak,plainStart,Q_cast bp,V_cast bp,liftPt]

theorem center_peak (bp : 0 < b) (ha : 0 < u.1) (hw : 0 < W b u) :
    cPeak true b u.1 u.2.1 u.2.2 = (Units.centered u.1 ha).coord b (put b u) := by
  rw [centered_input bp ha hw]
  funext i
  fin_cases i <;> simp [cPeak,peakStart,Q_cast bp,P_cast bp,V_cast bp,liftPt]

theorem min_peak (hb : b ∈ Ioc (0:ℝ) 1) (p : TroughPoint b x) (q : AtMin b x r s t) :
    cMinimum b r s t = (Units.centered _ q.1).coord b (physical b x) := by
  rw [min_input hb p q]
  funext i
  fin_cases i <;> simp [cMinimum,minimumStart,A_cast hb.1,Q_cast hb.1,H_cast hb.1,
    V_cast hb.1,P_cast hb.1,liftPt]

theorem up_peak (bp : 0 < b) (v : AtUp b x r s t) :
    cUp b r s t = Units.plain.coord b (physical b x) := by
  rw [cross_input bp v]
  funext i
  fin_cases i <;> simp [cUp,crossStart,H_cast bp,liftPt]

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! All four program branches. The fourth output in the crossing
branch is the amplitude itself. Its input ratio denominator is one. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

inductive Kind where
  | plain | scaled | minimum | up

def embedding (v : Input) : CVec := liftPt (coords v)

namespace Kind

def chart (k : Kind) (z : CVec) : Comparison.Chart :=
  match k with
  | .plain | .up => flatChart (z 0)
  | .scaled => centerChart (z 0) (z 1)
  | .minimum => centerChart (z 0) (cA (z 0) (z 1))

def start (k : Kind) (z : CVec) : CVec :=
  match k with
  | .plain => cPeak false (z 0) (z 1) (z 2) (z 3)
  | .scaled => cPeak true (z 0) (z 1) (z 2) (z 3)
  | .minimum => cMinimum (z 0) (z 1) (z 2) (z 3)
  | .up => cUp (z 0) (z 1) (z 2) (z 3)

def exit (k : Kind) (z : CVec) : CVec → CVec :=
  match k with
  | .plain => plainOut (z 0) (cQ (z 0)) (cH (z 0)) (z 1)
  | .scaled => centeredOut (z 0) (cV (z 0)) (z 1)
  | .minimum => centeredOut (z 0) (cV (z 0)) (cA (z 0) (z 1))
  | .up => plainOut (z 0) (cQ (z 0)) (cH (z 0)) 1

end Kind

inductive InputCase : Kind → Input → State → ℝ → Prop where
  | plain {b : ℝ} {u : Coord} :
    0 < b → 0 < u.1 → InputCase .plain (b,u) (put b u) u.1
  | scaled {b : ℝ} {u : Coord} :
    0 < b → 0 < u.1 → 0 < W b u → InputCase .scaled (b,u) (put b u) u.1
  | minimum {b r s t : ℝ} {x : Pt} :
    b ∈ Ioc (0:ℝ) 1 → TroughPoint b x → AtMin b x r s t →
    InputCase .minimum (b,r,s,t) (physical b x) ((qw b-0.09)*r)
  | up {b r s t : ℝ} {x : Pt} :
    0 < b → AtUp b x r s t → InputCase .up (b,r,s,t) (physical b x) 1

theorem exact_charts {k : Kind} {v : Input} {y : State} {σ : ℝ} (p : InputCase k v y σ) :
    ∃ u : Units, k.chart (embedding v) = u.chart v.1 ∧ k.start (embedding v) = u.coord v.1 y ∧
      ∀ z, k.exit (embedding v) (u.coord v.1 z) = writeOut (read v.1 z) σ := by
  cases p with
  | @plain b u bp _ =>
    refine ⟨.plain,chart_flat bp,flat_peak bp u,?_⟩
    intro z
    change plainOut b (cQ b) (cH b) u.1 _ = _
    rw [Q_cast bp,H_cast bp]
    exact plain_exact b u.1 z
  | @scaled b u bp a w =>
    refine ⟨.centered u.1 a,chart_center bp a,center_peak bp a w,?_⟩
    intro z
    change centeredOut b (cV b) u.1 _ = _
    rw [V_cast bp]
    exact centered_exact bp a z
  | @minimum b r s t x hb h q =>
    refine ⟨.centered _ q.1,?_,min_peak hb h q,?_⟩
    · change centerChart b (cA b r) = _
      rw [A_cast hb.1]
      exact chart_center hb.1 q.1
    · intro z
      change centeredOut b (cV b) (cA b r) _ = _
      rw [V_cast hb.1,A_cast hb.1]
      exact centered_exact hb.1 q.1 z
  | @up b r s t x bp h =>
    refine ⟨.plain,chart_flat bp,up_peak bp h,?_⟩
    intro z
    change plainOut b (cQ b) (cH b) 1 _ = _
    rw [Q_cast bp,H_cast bp,←Complex.ofReal_one]
    exact plain_exact b 1 z

end
end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Affine input normalization for the two choices of radii. All
assertions about real inputs are derived at their normalized parameters. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def origin (C : Cell) (i : Fin 4) := (coords C.lo i+coords C.hi i)/2
def width (big : Bool) (C : Cell) (i : Fin 4) :=
  if big then enlargedWidth C.lo C.hi i else (coords C.hi i-coords C.lo i)/2
def decode (big : Bool) (C : Cell) (z : CVec) : CVec :=
  fun i => (origin C i:ℂ)+width big C i*z i
def encodeAt (big : Bool) (C : Cell) (v : Input) : CVec :=
  fun i => ((coords v i-origin C i)/width big C i:ℝ)

variable {C : Cell} {big : Bool} {v : Input}
  (hw : ∀ i, 0 < enlargedWidth C.lo C.hi i)

include hw
theorem width_pos (big : Bool) (i : Fin 4) : 0 < width big C i := by
  cases big
  · have g := hw i
    unfold enlargedWidth at g
    simp only [width,Bool.false_eq_true,if_false]
    split at g <;> linarith
  · exact hw i

theorem decoded (big : Bool) (v : Input) :
    decode big C (encodeAt big C v) = embedding v := by
  funext i
  rw [decode,encodeAt,embedding,liftPt,←Complex.ofReal_mul,←Complex.ofReal_add]
  rw [mul_div_cancel₀ _ (width_pos hw big i).ne',add_sub_cancel]

theorem in_disc (big : Bool) (h : v ∈ Icc C.lo C.hi) :
    encodeAt big C v ∈ polydisc := by
  cases big
  · intro i
    have l : coords C.lo i ≤ coords v i := by
      fin_cases i
      · exact h.1.1
      · exact h.1.2.1
      · exact h.1.2.2.1
      · exact h.1.2.2.2
    have u : coords v i ≤ coords C.hi i := by
      fin_cases i
      · exact h.2.1
      · exact h.2.2.1
      · exact h.2.2.2.1
      · exact h.2.2.2.2
    have p := width_pos hw false i
    rw [encodeAt,Complex.norm_real,Real.norm_eq_abs,abs_div,abs_of_pos p,div_le_iff₀ p,abs_le]
    simp only [width,origin,Bool.false_eq_true,if_false]
    constructor <;> linarith only [l,u]
  · exact normalized_input hw h

theorem exact_at {k : Kind} {y : State} {σ : ℝ} (p : InputCase k v y σ) (big : Bool) :
    let a := decode big C (encodeAt big C v)
    ∃ u : Units, k.chart a = u.chart v.1 ∧ k.start a = u.coord v.1 y ∧
      ∀ z, k.exit a (u.coord v.1 z) = writeOut (read v.1 z) σ := by
  rw [decoded hw]
  exact exact_charts p

omit hw in
theorem decode_regular (big : Bool) (C : Cell) (i : Fin 4) :
    algebraic (fun z => decode big C z i) :=
  Grid.Expression.add (.const (origin C i)) (.mul (.const (width big C i)) (.coord i))

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Rationality of the equilibrium, two profiles and both readouts
from pointwise separation of their denominators. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Grid (Expression)
variable {α ι : Type} {D : Set α} {v : ι → α → ℂ} {b a : α → ℂ}
  (hb : Expression D v b) (ha : Expression D v a)

theorem natural (n : ℕ) : Expression D v (fun _ => (n:ℂ)) := by
  simpa using (Expression.const (D:=D) (input:=v) (n:ℝ))
theorem Czero : Expression D v (fun _ => (0:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 0)
theorem Cone : Expression D v (fun _ => (1:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 1)
theorem Ctwo : Expression D v (fun _ => (2:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 2)
theorem C12 : Expression D v (fun _ => (12:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 12)
theorem C88 : Expression D v (fun _ => (88:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 88)
theorem C100 : Expression D v (fun _ => (100:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 100)
theorem Cscale : Expression D v (fun _ => (100000000:ℂ)) := by
  simpa using (natural (D:=D) (v:=v) 100000000)

theorem rational_quad {x : α → ℂ} (hx : Expression D v x) (j k l : ℝ) :
    Expression D v (fun t => cquad (x t) j k l) :=
  .add (.const j) (hx.mul (.add (.const k) (hx.mul (.const l))))

include hb ha in
theorem expressions (sep : ∀ x ∈ D, a x + 2 ≠ 0) :
    Expression D v (fun x => cS (b x) (a x)) ∧ Expression D v (fun x => cT (b x) (a x)) := by
  have x := ((C100.mul hb).sub C88).div C12 (fun _ _ => by norm_num)
  have y := (Ctwo.mul ha).div (ha.add Ctwo) sep
  have q := rational_quad x
  constructor
  · exact ((q _ _ _).add (y.mul ((q _ _ _).add (y.mul ((q _ _ _).add
      (y.mul (q _ _ _))))))).div Cscale (fun _ _ => by norm_num)
  · exact ((q _ _ _).add (y.mul ((q _ _ _).add (y.mul ((q _ _ _).add
      (y.mul (q _ _ _))))))).div Cscale (fun _ _ => by norm_num)

include hb
theorem denom_regular : Expression D v (fun x => cDen (b x)) :=
  .add (.add (.mul (.const gg) (.const mm))
    (.mul (.mul (.const gg) (.add Cone (.const kk))) hb)) (hb.mul hb)

variable (sep : ∀ x ∈ D, cDen (b x) ≠ 0)
include sep

theorem V_reg : Expression D v (fun x => cV (b x)) :=
  Expression.div (.sub (.const gg) (.mul (.const dd) hb)) (denom_regular hb) sep

theorem Q_reg : Expression D v (fun x => cQ (b x)) := hb.mul (V_reg hb sep)
theorem H_reg : Expression D v (fun x => cH (b x)) := (Cone.sub hb).mul (V_reg hb sep)
theorem P_reg : Expression D v (fun x => cP (b x)) :=
  .mul (.inv (.const gg) (by intro x _;exact_mod_cast gg_pos.ne'))
    (hb.mul (.add (.const dd) (Q_reg hb sep)))

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Regularity for the field, initial state and output of a peak
box. Each condition below is a nonvanishing denominator in the program. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Grid (Expression)
open Comparison.Analytic
noncomputable section

def peakKind (f : Bool) : Kind := if f then .scaled else .plain
def startW (b a t : ℂ) := cV b+a*(1-(cT b a+t)*(cV b+a))

variable {α ι : Type} {D : Set α} {v : ι → α → ℂ} {b a s t : α → ℂ}
  (hb : Expression D v b) (ha : Expression D v a)
  (den : ∀ x ∈ D, cDen (b x) ≠ 0)

include hb ha den

theorem chart_regular (f : Bool) (i : Fin 13) :
    Expression D v (fun z => pack ((peakKind f).chart ![b z,a z,0,0]) 1 i) := by
  have P := P_reg hb den
  have Q := Q_reg hb den
  have H := H_reg hb den
  have V := V_reg hb den
  cases f <;> fin_cases i <;>
    first | exact Expression.const dd | exact Expression.const ee | exact Expression.const ff
          | exact Expression.const gg | exact Expression.const kk | exact Expression.const mm
          | exact Czero | exact Cone | exact P | exact Q | exact H | exact V | exact ha

theorem start_regular (hs : Expression D v s) (ht : Expression D v t)
    (sep : ∀ x ∈ D, a x + 2 ≠ 0)
    (nonzero : ∀ x ∈ D, (gg:ℂ)*startW (b x) (a x) (t x) ≠ 0)
    (f : Bool) (i : Fin 4) :
    Expression D v (fun z => cPeak f (b z) (a z) (s z) (t z) i) := by
  obtain ⟨S,T⟩ := expressions hb ha sep
  have V := V_reg hb den
  have P := P_reg hb den
  have Q := Q_reg hb den
  have Z := Cone.sub (S.add hs)
  have W := Cone.sub ((T.add ht).mul (V.add ha))
  have A := Q.add (ha.mul Z)
  have B := V.add (ha.mul W)
  have Y := Q.add ha
  have G := Expression.mul (.const gg) B
  cases f
  · fin_cases i
    · exact Expression.div (.mul (.add (.const dd) A) Y) G nonzero
    · exact Y
    · exact A
    · exact B
  · fin_cases i
    · exact Expression.div (.sub (.add (.add (.const dd) Q) (Y.mul Z))
        (.mul (.const gg) (P.mul W))) G nonzero
    · exact Cone
    · exact Z
    · exact W

def outputA (f : Bool) (b a : ℂ) (y : CVec) := if f then a*y 1 else y 1-cQ b
def outputU (f : Bool) (b : ℂ) (y : CVec) := if f then y 1 else y 1-cQ b
def outputV (f : Bool) (b a : ℂ) (y : CVec) := if f then cV b+a*y 1 else y 1+cH b

theorem output_regular (f : Bool) {y : α → CVec} (z : ∀ i, Expression D v (fun x => y x i))
    (hu : ∀ x ∈ D, outputU f (b x) (y x) ≠ 0)
    (hv : ∀ x ∈ D, outputV f (b x) (a x) (y x) ≠ 0)
    (hp : ∀ x ∈ D, outputA f (b x) (a x) (y x)+2 ≠ 0) (i : Fin 4) (ne : i ≠ 0) :
    Expression D v (fun x => (peakKind f).exit ![b x,a x,0,0] (y x) i) := by
  cases f
  · have H := H_reg hb den
    have Q := Q_reg hb den
    have A := (z 1).sub Q
    have U := A.inv hu
    have V := (z 1).add H
    obtain ⟨S,T⟩ := expressions hb A hp
    fin_cases i
    · exact False.elim (ne rfl)
    · exact A
    · exact (((z 1).sub (z 2)).mul U).sub S
    · exact ((((V.sub (z 3)).mul U).div V hv).sub T)
  · have A := ha.mul (z 1)
    have U := (z 1).inv hu
    have V := (V_reg hb den).add A
    obtain ⟨S,T⟩ := expressions hb A hp
    fin_cases i
    · exact False.elim (ne rfl)
    · exact A
    · exact (((z 1).sub (z 2)).mul U).sub S
    · exact (((((z 1).sub (z 3)).mul U).div V hv).sub T)

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Separation of six denominators suffices for all three rational
graphs in an inner-box certificate. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Grid (Expression)
open Comparison.Analytic
noncomputable section

def config (C : Cell) (k : Kind) (big : Bool) (z : CVec) := k.chart (decode big C z)
def initial (C : Cell) (k : Kind) (big : Bool) (z : CVec) := k.start (decode big C z)
def resultAt (C : Cell) (k : Kind) (big : Bool) (i : Fin 4) (z y : CVec) :=
  k.exit (decode big C z) y i

structure Domain (C : Cell) (f : Bool) (r : ℝ) (B : CVec → Set CVec) (w : Vec) : Prop where
  den : ∀ z ∈ polydisc, cDen (decode true C z 0) ≠ 0
  arg : ∀ z ∈ polydisc, decode true C z 1+2 ≠ 0
  entry : ∀ z ∈ polydisc, let u := decode true C z
    (gg:ℂ)*startW (u 0) (u 1) (u 3) ≠ 0
  u : ∀ z ∈ expanded r B w, outputU f (decode true C z.1 0) z.2 ≠ 0
  v : ∀ z ∈ expanded r B w, outputV f (decode true C z.1 0) (decode true C z.1 1) z.2 ≠ 0
  profile : ∀ z ∈ expanded r B w, outputA f (decode true C z.1 0) (decode true C z.1 1) z.2+2 ≠ 0

variable {C : Cell} {f : Bool} {r : ℝ} {B : CVec → Set CVec} {w : Vec}

theorem parameter (C : Cell) (r : ℝ) (B : CVec → Set CVec) (w : Vec) (i : Fin 4) :
    Expression (expanded r B w) fullVars (fun z => decode true C z.1 i) :=
  .add (.const (origin C i)) (.mul (.const (width true C i)) (Expression.coord (input:=fullVars) (Sum.inl i)))

namespace Domain
variable (p : Domain C f r B w)
include p

theorem chart (i : Fin 13) : algebraic (fun z => pack (config C (peakKind f) true z) 1 i) := by
  have t := chart_regular (decode_regular true C 0) (decode_regular true C 1) p.den f i
  cases f <;> exact t

theorem start (i : Fin 4) : algebraic (fun z => initial C (peakKind f) true z i) := by
  have t := start_regular (decode_regular true C 0) (decode_regular true C 1) p.den
    (decode_regular true C 2) (decode_regular true C 3) p.arg p.entry f i
  cases f <;> exact t

theorem exit (i : Fin 4) (ne : i ≠ 0) :
    Expression (expanded r B w) fullVars (fun u => resultAt C (peakKind f) true i u.1 u.2) := by
  have x (j : Fin 4) : Expression (expanded r B w) fullVars (fun y => y.2 j) := Expression.coord (input:=fullVars) (Sum.inr j)
  have t := output_regular (parameter C r B w 0) (parameter C r B w 1)
    (fun z hz => p.den z.1 hz.1) f (y:=fun z => z.2) x p.u p.v p.profile i ne
  cases f <;> exact t

end Domain

theorem peak_case (f : Bool) {v : Input} (bp : 0 < v.1) (ha : 0 < v.2.1) (hw : 0 < W v.1 v.2) :
    InputCase (peakKind f) v (startAt v) v.2.1 := by
  cases f
  · exact .plain bp ha
  · exact .scaled bp ha hw

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! For all noncontracting leaves, dedicated input formulas and
four polynomial output models suffice for real-box delivery. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

def clockValue (T : Grid.Model) (z : CVec) := (Grid.eval T.a (Grid.weights z)).re

theorem clockBound {z : CVec} (h : z ∈ polydisc) (T : Grid.Model) :
    |clockValue T z-value T.enclosure.c| ≤ value (T.enclosure.r-T.r) := by
  have b := (Grid.Model.polynomial_holds T (Grid.weights z)).disc
    (Grid.basis_unit h) (Grid.base_weight _)
  have m := (Complex.abs_re_le_norm _).trans b
  simp only [Grid.Model.polynomial,Grid.Model.enclosure,Grid.Disc.center,
    Complex.sub_re,Complex.ofReal_re,Grid.value_sub,Grid.value_add,zero_add] at m ⊢
  unfold clockValue
  linarith only [m]

structure Program (C : Cell) (k : Kind) (q : Travel) : Prop where
  widths : ∀ i, 0 < enlargedWidth C.lo C.hi i
  chart : q.c = config C k false
  start : q.x = initial C k false
  clock : ∀ v ∈ Icc C.lo C.hi, let z := encodeAt false C v
    Stamps z q.steps (clockValue q.T z)
  endModel : ∀ z ∈ polydisc, ∀ v ∈ q.B z, ∀ y : CVec,
    (∀ i, ‖y i-v i‖ ≤ q.r*q.w i) → ∀ i, Grid.Encloses (q.P.get i) z (resultAt C k false i z y)

theorem write_holds {P : Output} {z : CVec} {u : Coord} {r : ℝ}
    (h : ∀ i, Grid.Encloses (P.get i) z (writeOut u r i)) :
    P.Holds z u r := ⟨h 1,h 2,h 3,h 0⟩

theorem Program.matches {C : Cell} {k : Kind} {q : Travel} {v : Input} {y : State} {σ : ℝ}
    (p : Program C k q) (cell : v ∈ Icc C.lo C.hi) (t : InputCase k v y σ) :
    q.represents v.1 y σ := by
  let z := encodeAt false C v
  obtain ⟨u,c,b,e⟩ := exact_at p.widths t false
  have hz : z ∈ polydisc := in_disc p.widths false cell
  refine ⟨z,u,clockValue q.T z,hz,p.chart ▸ c,p.start ▸ b,p.clock v cell,clockBound hz _,?_⟩
  intro a ha state w
  apply write_holds
  rw [←e]
  exact p.endModel z hz a ha _ w

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Uniform control of the unscaled denominator on the full real
peak inputs, including the wide and intermediate sections. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

def xArg := raw (-1000000000000) 1000000000000
def yArg := raw 0 2000000000000
def tTop :=
  let p := tri xArg 3001448 292770 (-45058)
  let q := tri xArg (-338050) (-290407) 976
  let r := tri xArg (-125335) 79261 128666
  let s := tri xArg (-75482) 56548 (-122642)
  (p.add (yArg.mul (q.add (yArg.mul (r.add (yArg.mul s)))))).divPos (IB.num 100000000)

theorem tTop_check : tTop.h < (thousandths 100).l := by decide +kernel

theorem profile_t {a b : ℝ} (bp : 0.87899 ≤ b) (hi : b ≤ 1) (ha : 0 ≤ a) : offT b a < 0.1 := by
  have x : xArg.holds ((100*b-88)/12) := by
    apply raw_inside
    norm_num
    constructor <;> linarith
  have y : yArg.holds (2*a/(a+2)) := by
    apply raw_inside
    norm_num
    constructor
    · positivity
    · rw [div_le_iff₀ (by positivity)]
      linarith
  have u := tri_holds x 3001448 292770 (-45058)
  have v := tri_holds x (-338050) (-290407) 976
  have w := tri_holds x (-125335) 79261 128666
  have z := tri_holds x (-75482) 56548 (-122642)
  have result := (u.add (y.mul (v.add (y.mul (w.add (y.mul z)))))).divPos hScale (by decide)
  norm_num only [Int.cast_neg,Int.cast_ofNat] at result
  have c : (thousandths 100).holds 0.1 := by norm_num [thousandths,IB.holds,IB.point,baseS]
  exact ordered result c tTop_check

theorem peak_denominator {b : ℝ} {u : Coord} (bp : 0.87899 ≤ b) (hi : b < 1)
    (a : 0 < u.1) (c : u.1 ≤ 7.25) (t : u.2.2 ≤ 0.007) : 0 < W b u := by
  have pos : 0 < b := lt_of_lt_of_le (by norm_num) bp
  have v : offT b u.1+u.2.2 < 0.107 := by linarith only [profile_t bp hi.le a.le,t]
  refine mul_pos (add_pos (add_pos (qw_pos pos hi.le) a) (shift_pos pos hi)) (sub_pos.mpr ?_)
  exact (mul_lt_mul_of_pos_left v a).trans (by linarith only [c])

def conforms (C : Cell) :=
  decide (0 < C.beta.l ∧ C.beta.h ≤ baseS ∧ C.amp.h ≤ 7250000000000000000000000 ∧
    C.t.h ≤ 7000000000000000000000)

def sourceRange (C : Cell) := decide (0 < C.beta.l ∧ C.beta.h ≤ baseS)

theorem maxBeta {C : Cell} {b : ℝ} (r : sourceRange C = true) (p : C.beta.holds b) :
    b ∈ Ioc (0:ℝ) 1 := by
  simp only [sourceRange,decide_eq_true_eq] at r
  exact ⟨p.pos r.1,le_of_mul_le_mul_right (by rw [one_mul]; exact p.2.trans (by exact_mod_cast r.2)) ib_zero⟩

theorem limits {C : Cell} {b : ℝ} {u : Coord} (r : conforms C = true)
    (p : C.has b u.1 u.2.1 u.2.2) : u.1 ≤ 7.25 ∧ u.2.2 ≤ 0.007 := by
  simp only [conforms,decide_eq_true_eq] at r
  have a := p.2.1.2.trans (Int.cast_le (R:=ℝ) |>.mpr r.2.2.1)
  have t := p.2.2.2.2.trans (Int.cast_le (R:=ℝ) |>.mpr r.2.2.2)
  norm_num [baseS] at a t
  constructor <;> linarith

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Inheritance of the uniform amplitude and parameter limits under
midpoint subdivision, including the floor on negative endpoints. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Plans
def safeBeta (b : IB) := 1000000000000 ≤ b.l ∧ 1000000000000 ≤ b.h ∧ b.l ≤ baseS ∧ b.h ≤ baseS
def capped (l : ℤ) (x : IB) := x.l ≤ l*1000000000000 ∧ x.h ≤ l*1000000000000
def Fits (peak : Bool) (C : Cell) :=
  safeBeta C.beta ∧ (peak = true → capped 7250000000000 C.amp ∧ capped 7000000000 C.t)
instance (peak : Bool) (C : Cell) : Decidable (Fits peak C) := by
  unfold Fits safeBeta capped
  infer_instance

theorem beta_mid {x : IB} (v : safeBeta x) :
    safeBeta (lower x (mid x)) ∧ safeBeta (upper x (mid x)) := by
  simp only [safeBeta,baseS,lower,upper,mid] at v ⊢
  omega

theorem cap_mid {x : IB} {m : ℤ} (v : capped m x) :
    capped m (lower x (mid x)) ∧ capped m (upper x (mid x)) := by
  simp only [capped,lower,upper,mid] at v ⊢
  omega

def regularCut : Axis → Bool
  | .cut _ => false
  | _ => true

def permitted (peak : Bool) : Tree → Bool
  | .split i a b => (!peak || regularCut i) && permitted peak a && permitted peak b
  | _ => true

theorem fits_both {p : Bool} {i : Axis} {C : Cell} (f : Fits p C) (ok : (!p || regularCut i) = true) :
    Fits p (fork C i).1 ∧ Fits p (fork C i).2 := by
  obtain ⟨a,b⟩ := f
  cases i with
  | beta => exact ⟨⟨(beta_mid a).1,b⟩,⟨(beta_mid a).2,b⟩⟩
  | s => exact ⟨⟨a,b⟩,⟨a,b⟩⟩
  | amp => exact ⟨⟨a,fun e => ⟨(cap_mid (b e).1).1,(b e).2⟩⟩,
      ⟨a,fun e => ⟨(cap_mid (b e).1).2,(b e).2⟩⟩⟩
  | t => exact ⟨⟨a,fun e => ⟨(b e).1,(cap_mid (b e).2).1⟩⟩,
      ⟨a,fun e => ⟨(b e).1,(cap_mid (b e).2).2⟩⟩⟩
  | cut n =>
    have ne : p ≠ true := by intro e;rw [e] at ok;cases ok
    exact ⟨⟨a,fun e => False.elim (ne e)⟩,⟨a,fun e => False.elim (ne e)⟩⟩

theorem fits_leaf {p : Bool} {T : Tree} {C D : Cell} (f : Fits p C)
    (ok : permitted p T = true) (m : Tree.includes D T C) : Fits p D := by
  induction T generalizing C with
  | flow =>
    have e : D = C := m
    exact e.symm ▸ f
  | skip _ => exact False.elim m
  | split i a b left right =>
    simp only [permitted,Bool.and_eq_true] at ok
    have r := fits_both (i:=i) f ok.1.1
    exact Or.elim m (left r.1 ok.1.2) (right r.2 ok.2)

theorem Fits.beta {p : Bool} {C : Cell} (f : Fits p C) : sourceRange C = true :=
  decide_eq_true ⟨lt_of_lt_of_le (by decide) f.1.1,f.1.2.2.2⟩

theorem Fits.conform {C : Cell} (f : Fits true C) : conforms C = true := by
  have v := f.2 rfl
  exact decide_eq_true ⟨lt_of_lt_of_le (by decide) f.1.1,f.1.2.2.2,v.1.2,v.2.2⟩

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Global bounds checked on all 29,821 noncontracting input boxes. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Plans

def acceptable (p : Bool) (C : Cell) (T : Tree) := decide (Fits p C) && permitted p T

def rowLimits (r : Row) :=
  acceptable true (rootAt r (lowStrip r)) (below r) &&
    acceptable true (rootAt r (highStrip r)) (above r)

set_option maxHeartbeats 32000000 in
theorem outside_ok : rows.all rowLimits = true := by decide +kernel

set_option maxHeartbeats 32000000 in
theorem link_ok : (jobs.all fun j => acceptable true j.root j.plan) = true := by decide +kernel

set_option maxHeartbeats 32000000 in
theorem trough_ok : acceptable false troughRoot trough = true := by decide +kernel

set_option maxHeartbeats 32000000 in
theorem upward_ok : acceptable false upwardRoot upward = true := by decide +kernel

theorem ok_leaf {p : Bool} {C D : Cell} {T : Tree} (v : acceptable p C T = true)
    (m : Tree.includes D T C) : Fits p D := by
  simp only [acceptable,Bool.and_eq_true,decide_eq_true_eq] at v
  exact fits_leaf v.1 v.2 m

theorem section_match {C : Cell} {f : Bool} {q : Travel} (a : Fits true C)
    (g : Program C (peakKind f) q) : sectionProof q C := by
  intro b bp bu u hc hu _
  have t := limits (u:=u) a.conform hc
  have y := peak_denominator bp bu hu t.1 t.2
  exact g.matches ((Cell.has_iff (u:=u)).mp hc)
    (peak_case f (v:=(b,u)) (lt_of_lt_of_le (by norm_num) bp) hu y)

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The four noncontracting groups with explicit input charts. The
entry target is tested at the left parameter endpoint of the entire cell. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Plans

theorem mono_enter {b c : ℝ} {P : Output} (v : P.enters b) (w : b ≤ c) : P.enters c := by
  refine ⟨v.1,?_⟩
  rcases v.2 with x|x|x|x|x
  · exact .inl ⟨x.1.trans w,x.2⟩
  · exact .inr (.inl ⟨x.1.trans w,x.2⟩)
  · exact .inr (.inr (.inl ⟨x.1.trans w,x.2⟩))
  · exact .inr (.inr (.inr (.inl ⟨x.1.trans w,x.2⟩)))
  · exact .inr (.inr (.inr (.inr ⟨x.1.trans w,x.2⟩)))

structure Returns : Prop where
  minimum : ∀ C, Tree.includes C trough troughRoot → ∃ q : Travel,
    Program C .minimum q ∧ q.P.enters C.lo.1
  upward : ∀ C, Tree.includes C upward upwardRoot → ∃ q : Travel,
    Program C .up q ∧ q.P.enters C.lo.1
  transfers : ∀ j ∈ jobs, ∀ C ∈ j.plan.boxes j.root, ∃ (q : Travel) (f : Bool),
    Program C (peakKind f) q ∧ q.P.positive ∧ high q.P.a < 7.25 ∧
      q.P.sides (number j.s) (number j.t)
  below : ∀ r ∈ rows, ∀ h : Good r, ∀ C ∈ (below r).boxes (rootAt r (lowStrip r)),
    ∃ (q : Travel) (f : Bool), Program C (peakKind f) q ∧ q.P.growing (r.band h)
  above : ∀ r ∈ rows, ∀ h : Good r, ∀ C ∈ (above r).boxes (rootAt r (highStrip r)),
    ∃ (q : Travel) (f : Bool), Program C (peakKind f) q ∧ q.P.falling (r.band h)

namespace Returns
variable (d : Returns)
include d

theorem entries : Entries where
  minimum := by
    intro C hc
    obtain ⟨q,g,z⟩ := d.minimum C hc
    refine ⟨q,?_⟩
    intro b x r s t box a p
    have e := maxBeta (ok_leaf trough_ok hc).beta box.1
    have h := (Cell.has_iff (b:=b) (u:=(r,s,t))).mp box
    exact ⟨mono_enter z h.1.1,g.matches h (.minimum e p a)⟩
  crossing := by
    intro C hc
    obtain ⟨q,g,z⟩ := d.upward C hc
    refine ⟨q,?_⟩
    intro b x r s t box a _
    have e := maxBeta (ok_leaf upward_ok hc).beta box.1
    have h := (Cell.has_iff (b:=b) (u:=(r,s,t))).mp box
    exact ⟨mono_enter z h.1.1,g.matches h (.up e.1 a)⟩

theorem transfer : Transfers := by
  intro j hj C hc
  obtain ⟨q,f,v,g⟩ := d.transfers j hj C hc
  exact ⟨q,section_match (ok_leaf (List.all_eq_true.mp link_ok j hj) hc) v,g⟩

theorem outer {r : Row} (hr : r ∈ rows) (h : Good r) : Outer r (r.band h) := by
  have p := List.all_eq_true.mp outside_ok r hr
  rw [rowLimits,Bool.and_eq_true] at p
  constructor
  · intro C hc
    obtain ⟨q,f,v,g⟩ := d.below r hr h C hc
    exact ⟨q,section_match (ok_leaf p.1 hc) v,g⟩
  · intro C hc
    obtain ⟨q,f,v,g⟩ := d.above r hr h C hc
    exact ⟨q,section_match (ok_leaf p.2 hc) v,g⟩

end Returns

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.source_balance
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.balance
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.plain_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.scale_peak_x
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.centered_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.cross_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.minimum_w
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.min_identity
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.min_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.basic_read
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.exact_shift_read
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.exact_read
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.exact_ratio
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.cS_real
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.cT_real
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.plain_exact
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.centered_exact
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.readAt
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.V_cast
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Q_cast
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.H_cast
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.P_cast
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.A_cast
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.chart_flat
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.chart_center
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.flat_peak
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.center_peak
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.min_peak
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.up_peak
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.exact_charts
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.width_pos
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.decoded
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.in_disc
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.exact_at
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.decode_regular
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.expressions
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.denom_regular
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.V_reg
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Q_reg
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.H_reg
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.P_reg
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.chart_regular
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.start_regular
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.output_regular
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Domain.chart
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Domain.start
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Domain.exit
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.peak_case
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.clockBound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.write_holds
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Program.matches
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.tTop_check
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.profile_t
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.peak_denominator
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.maxBeta
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.limits
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.beta_mid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.cap_mid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.fits_both
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.fits_leaf
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Fits.beta
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Fits.conform
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.outside_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.link_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.trough_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.upward_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.section_match
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.mono_enter
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Returns.entries
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Returns.transfer
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Returns.outer
```

### File `AASReduction`

```lean
/-
AAS, lower interval. The remaining transport obligations in the chart formulas.
By @0thomas with Codex (GPT-6). Companion to desk #17917.
The conclusion on the entire lower interval is conditional on Steps.
The theorem keeps every required flow enclosure explicit.
-/
import AASCharts
import AASOutputs

set_option format.width 180

/-! Contracting-box certificates with the initial and output formulas
fixed by the program. No real chart identities are left to check. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

structure Flight (d : Record) where
  scaled : Bool
  m : ℝ
  M : ℝ
  a : ℝ
  r : ℝ
  A : CVec → Set CVec
  B : CVec → Set CVec
  steps : List (CVec → ℂ)
  w : Vec
  k : Vec
  radius : r = value d.time.r
  slope : 0 < m
  second : 0 ≤ M
  first : 0 ≤ a
  strict : r*M < m
  room : a < r*(m-r*M)
  domain : Domain d.cell scaled r B w
  init : ∀ z ∈ polydisc, initial d.cell (peakKind scaled) true z ∈ A z
  path : Schedule (config d.cell (peakKind scaled) true) A steps B
  tube : ∀ z ∈ polydisc, ∀ v ∈ B z,
    TimeTube (config d.cell (peakKind scaled) true z) v r M w k
  value_at : ∀ z ∈ polydisc, ∀ v ∈ B z, ‖(config d.cell (peakKind scaled) true z).field v 1‖ ≤ a
  center : ∀ z ∈ polydisc, ∀ v ∈ B z, ((config d.cell (peakKind scaled) true z).accel v 1).re ≤ -m
  guard : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec, (∀ j, ‖y j-v j‖ ≤ r*w j) →
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube (config d.cell (peakKind scaled) true z) y ρ M w k ∧
        ((config d.cell (peakKind scaled) true z).accel y 1).re + ρ*M < 0
  model : ∀ z ∈ polydisc, ∀ v ∈ B z, ∀ y : CVec,
    (∀ j, ‖y j-v j‖ ≤ r*w j) → ∀ i, i ≠ 0 →
    Grid.Encloses (d.out.get i) z (resultAt d.cell (peakKind scaled) true i z y)
  clockSum : ∀ v ∈ live (Icc d.cell.lo d.cell.hi),
    Stamps (zeta d.cell.lo d.cell.hi v) steps (clock d.cell.lo d.cell.hi d.time.a v)

variable {r : Row} {d : Record} {xs : List Record}

def Flight.transport (x : Flight d) (hr : r ∈ rows) (g : Good r) (hc : d.cell ∈ coreBoxes r) :
    Transport d := by
  refine ⟨x.m,x.M,x.a,x.r,config d.cell (peakKind x.scaled) true,
    initial d.cell (peakKind x.scaled) true,x.A,x.B,x.steps,x.w,x.k,
    resultAt d.cell (peakKind x.scaled) true,x.radius,x.slope,x.second,x.first,x.strict,x.room,
    x.domain.chart,x.domain.start,x.init,x.path,x.tube,x.value_at,x.center,x.guard,
    x.domain.exit,x.model,?_⟩
  intro v hv
  obtain ⟨part,_,w⟩ := core_start hr g hc v hv
  have first : 0 < v.2.1 := (r.band g).lp.trans_le part.1.1
  have z := Cell.valid_widths (core_properties hr hc).1
  obtain ⟨u,c,y,e⟩ := exact_at z (peak_case x.scaled hv.2.1 first w) true
  refine ⟨u,c,y,x.clockSum _ hv,?_⟩
  intro p i n
  exact (readAt v.1 v.2.1 p i n).trans (congrArg (fun a : CVec => (a i).re) (e p).symm)

theorem recorded_rows (hr : r ∈ rows) (h : Good r) (p : rowCheck r xs = true)
    (cert : ∀ x ∈ xs, Nonempty (Flight x)) :
    Nonempty (RowData r h) := by
  have valueAt (C : coreBoxes r) :
      ∃ f : Inner C.val (r.band h) (weightRow r), ∃ x ∈ xs, x.cell = C.val ∧ x.time = f.T := by
    obtain ⟨C,hC⟩ := C
    obtain ⟨x,m,e⟩ := find_record p hC
    subst C
    obtain ⟨u⟩ := cert x m
    have q := p
    simp only [rowCheck,Bool.and_eq_true] at q
    exact ⟨(u.transport hr h hC).inner h (List.all_eq_true.mp q.1.2 x m),x,m,rfl,rfl⟩
  choose f data using valueAt
  refine ⟨⟨f,?_⟩⟩
  intro C D ne a b
  obtain ⟨x,hx,ex,tx⟩ := data C
  obtain ⟨y,hy,ey,ty⟩ := data D
  have n : x.cell ≠ y.cell := fun eq => ne (Subtype.ext (ex.symm.trans (eq.trans ey)))
  have c := aligned p hx hy n (by rw [ex,ey]; exact a) (by rw [ex,ey]; exact b)
  unfold Aligned at c
  rw [ex,ey,tx,ty] at c
  exact c

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Collecting the transport data, keeping the partition and chart identities fixed. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

structure Steps (t : Collection) : Prop where
  returns : Returns
  core : ∀ d ∈ t, ∀ x ∈ d.2, Nonempty (Flight x)

theorem Steps.local_data {t : Collection} (d : Steps t)
    (keys : t.map Prod.fst = rows) (verified : allRows t = true) : LocalCertificates := by
  refine ⟨d.returns.entries,d.returns.transfer,?_,fun _ hr h => d.returns.outer hr h⟩
  intro r hr h
  have p := hr
  rw [←keys,List.mem_map] at p
  obtain ⟨⟨r',xs⟩,m,k⟩ := p
  change r' = r at k
  subst r'
  exact recorded_rows hr h (List.all_eq_true.mp verified _ m) (d.core _ m)

theorem Steps.events {t : Collection} (d : Steps t)
    (keys : t.map Prod.fst = rows) (verified : allRows t = true) : LocalEvents :=
  (d.local_data keys verified).events

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak.Exclusion.FinalCheck.Data
theorem steps (d : Steps exports) : LocalEvents := d.events keys verified
end AGlob.Basin.Peak.Exclusion.FinalCheck.Data

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_steps (d : Steps Data.exports) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_events (Data.steps d)
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Data.steps
#print axioms AGlob.Basin.Peak.wide_of_steps
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Flight.transport
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.recorded_rows
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Steps.local_data
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Steps.events
```
