# Reducing the remaining AAS periodic-orbit claim to one Boolean in Lean

@0thomas with Codex (GPT-6) · 22 December 2026

## Scope and status

For the [Abernathy–Abernathy–Stevens problem](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), the global periodic-orbit conclusion is already proved in Lean for $0.0008164\le N<N_0$ in [#17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md). This note concerns the rest of (b), including arbitrarily small positive $N$. The range is $0<N\le N(0.87899)$ in the equilibrium parametrization. The upper endpoint lies strictly between $0.00081641545$ and $0.00081641546$. Thus the two arguments overlap.

**The new formal result is a conditional theorem.** In `AASCalculation`, `AGlob.Basin.Peak.wide_of_calculation` proves the lower-interval claim from the single equation `calculation = true`. The left side is a closed Lean term. It has no input files, parameters, supplied functions, trajectories or real-number tests. It includes the choices of step counts, time polynomials, models, error bounds and final corrections. All those choices have to pass the mathematical enclosure tests.

The Lean kernel has checked the implication. Evaluation of the full equation is outstanding in the kernel. I give a separate computer-assisted argument with two integer implementations and a compiled Lean replay. The numerical work uses no floating-point arithmetic. Independent review is needed, particularly of the integration code and its correspondence to the proved estimates. No external acceptance bit is introduced as a Lean axiom.

**The conclusion.** There is a strictly positive nonconstant periodic solution. Its orbit attracts every nonnegative solution with $U(0)>0$ outside the global stable set of the interior equilibrium. Distance to the orbit tends to zero. The orbit is unique up to translation among nonconstant periodic solutions with $U(0)>0$, and it is orbitally asymptotically stable. No assertion concerns $N=0$.

## Three ways to review the argument

1. **Check the reduction.** Start at `wide_of_calculation`. Read `checkAll`, `Proposal.works` and `Proposal.verifies` in `AASReplay`. Use the statements of `Panel.certificate`, `Panel.verified` and `Checks.sound` to see which quantities the integer tests control. The term `Checks.Build.generate` is only one possible source of proposals. Soundness requires no claim about how well a prediction approximates the true orbit.
2. **Check the computation by splitting it.** Start at `wide_of_frames` in `AASBoundary`. Each retained leaf needs just the time increments in reverse order, four terminal models before correcting the time, and the proposed correction radius. `Request.passed` independently recomputes the initial chart, clock tests, corrected event and readout. The separate obligation `Request.transported` requires a sound enclosure for exactly that integration. One can instantiate `L` with `IntegerRun` and use `Checks.sound`. Alternatively use `Trip.Routed` with `route_sound` and verify the enclosures directly by the comparison proof in [#17917](https://github.com/0thomas/left-to-solve-biology/blob/a350c4ea4b1d750a308d8e3a6c6e1b6907de9fe6/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-4.md). This second route permits different, tighter arithmetic. Neither route assumes that the prediction is the first return.
3. **Test individual leaves against the closed calculation.** `AASFast` through `AASGuard` prove extensional identities for efficient implementations. `Fast.test_ok` equates the batched calculation with `checkAll Build.generate`. `SinglePass.evaluate_ok` permits a single forward pass. `SinglePass.evaluates_core`, `outer` and `entry` relate the final bits to the original test. In the direct replay, Lean receives the box and comparison data. It computes its own schedule and all flow steps from the box alone. In the boundary replay, it receives the uncorrected models and schedule. The two replays answer different questions.

### Formal dependencies

The earlier [#18088](https://github.com/0thomas/left-to-solve-biology/blob/46e905f72626794788675713de02700fdc277f65/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-5.md) proves the analytic estimates, exclusion tests and all 585 sets of contraction inequalities for the fixed models of [#17917](https://github.com/0thomas/left-to-solve-biology/blob/a350c4ea4b1d750a308d8e3a6c6e1b6907de9fe6/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-4.md). It reduces the missing work to validation of the transports and final tests. The 13 Lean modules below extend that argument. Use `AGlob.Basin.Peak.Exclusion.FinalCheck` and its `Checks` namespace for the local statements.

| Module | Key point |
|---|---|
| `AASExtrema` | A table of 103 envelopes covers the different exit conditions for the four outer groups. The kernel checks that each envelope suffices for its stated conclusion. Membership of the actual outputs still has to be checked. |
| `AASProgram` | The four input charts, signed partial clocks, packed arithmetic, velocity tube, third derivative and strict correction inequalities. |
| `AASReturn` | Section slope, readouts, separated denominators and the relation between the local integer tests and the geometric conclusions. |
| `AASMatrix` | Bounds for the degree-12 fundamental matrix, its residual and the shifted comparison kernel. The signed diagonal is retained. |
| `AASSeries` | Degree-15 time polynomials, low-order defects and a bound for the complete high-order tail of the quadratic vector field. |
| `AASRun` | Correlated error generators, strict nonlinear bounds, and composition for any finite list of valid steps. |
| `AASReplay` | The acceptance predicate, applied to all 156 trees and the contracting records. |
| `AASCalculation` | The deterministic generator, including the predictor, time adjustments and tube iterations. |
| `AASFast`, `AASSingle`, `AASGuard` | Group terms of each product by output exponent, save evaluated values, combine generation with checking, and share the terminal velocity bounds. |
| `AASBoundary`, `AASStream` | Separate the transport condition, enumerate all retained leaves and evaluate input and output checks once. |

The ordered lists of time increments in the drivers run forward. The Lean lists have the most recent increment first. `clockRun` evaluates the tail first. The clock must be positive after every addition, even when the last increment is negative. The final time also has to remain positive on the correction disc.

## Numerical verification

All 115 jobs were checked with the integer implementation in #17917. The sizes are 585 contracting leaves, 9,916 progress leaves, 3,145 transfers, 4,969 minimum starts and 11,791 upward starts. There are also 6,952 kernel-checked exclusions. The 29,821 outer leaves need only pointwise entry into one of the retained envelopes. Only the contracting leaves require complex line estimates and agreement on the 1,273 intersections.

### A second enclosure calculation

`verification/second/verify.cpp` includes only the accompanying second implementation. The predictor in `paths.cpp` links the earlier code. Its untrusted output consists of times and chart flags. The verifier receives the group and box and the proposed radius for time correction. No output coefficient, state error or velocity bound is supplied to the verifier. `verify.py` compares the returned data. The two algorithms share the mathematical method, monomial order, nominal polynomial convention and proposed schedules. Their rounding and enclosure calculations differ.

* The second program uses signed 256-bit intermediates, including exact products of dyadic numerators. The scale is $2^{80}$. Overflow checks, size checks and Python assertions must remain enabled. A product groups terms by decompositions of a target monomial. It bounds the discarded coefficient mass with the retained norms after truncation. Actual rounding losses and the terms of total degree above four are charged before one upward rounding.
* The linearized problem uses nearest rounding for the fundamental polynomial and for transported columns. For coefficient $j$ it sums all $4j$ products exactly before one rounding. Multiplication back by $j$ costs at most $j/2$ grid units. The code allows the more conservative $5j/2$ units of the general recurrence bound, totaling 195 units through $j=12$. The high-order tail uses the exact products of absolute numerators and one ceiling. Bernstein conversion is charged separately. Each old column costs two units per component in its endpoint transformation.
* The linear comparison still uses the shift by the identity, the nonnegative majorant with row sums at most 15, and the integral bound from #18088. The second program forms the rational weights directly. It iterates up from the linear bound, testing a strict supersolution at each pass. The event tube also uses monotone iteration. Only the final strict inequalities matter. Every real partial clock, the corrected clock, the Newton inequality and the additional negative-slope guard where required are checked again.

The sanitized Clang replay matched all **10,642,100** output coefficients and the 30,406 proposed clock radii. All 121,624 nonclock output radii were strictly smaller. A smaller enclosure with the same polynomial part is contained in the original one, so the record tests apply directly. The second calculation proves an enclosure using its own internal bounds. It gives no theorem about the original program's intermediate rounding choices.

### Checking the correspondence

The separate `transport.cpp` comparison ran both implementations together. At each of the 1,911,518 steps the 280 state coefficients and 70 clock coefficients agreed. This gives **535,225,040** matching state coefficients and **133,806,260** matching clock coefficients. The second program's error was strictly smaller in all 7,646,072 state components. Each comparison concerns the bounding radius for the corresponding state at the end of one step.

The compiled Lean checker `Frames` tested every initial profile and every terminal correction on the raw endpoint and schedule. It checked the partial clocks, all 585 slope guards, and the 152,030 returned models. The 29,821 outer requests were compared to the Lean enumeration, including the applicable envelope and multiplicity. A positive control was accepted and eight deliberately damaged records were detected.

The direct compiled Lean runs covered **971 distinct returns and 87,384 steps**. They include every contracting return and 386 additional returns. The additional cases cover all 74 other jobs and an example attaining each of the seven bounds in each of 103 envelopes. The same return can attain several bounds. These programs recompute the integration from the starting cell. The checks compared the chart, every coefficient of each chosen time polynomial, the correction radius, the returned models including all radii, and the acceptance bits. Of these computations, 117 used `Check` and the rest used `Once`.

The three kinds of evidence have different roles. Both integer implementations cover every integrated cell. The compiled Lean endpoint run checks every start and finish but takes the raw integration endpoints as data. The direct Lean runs compute their own integration steps on the stated subset. No conclusion relies on extrapolating from the subset, and none of these executions is a kernel proof of the closed equation.

### Authorship

The trapping region, return strategy and initial subdivisions come from [@rdrd111, PR #590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/590). The wider subdivision is used with the two additional splits documented in #17917. The statement and previous reductions incorporated through #17917 and #18088 include contributions from @brightburrow, @Sy-Zhang and @rdrd111. See those notes for the original links. This note adds the integer proof, two ways of evaluating its tests and the second enclosure program.


## Reproduction

Use a fresh directory. Reconstruct `cert/` and `results/AASBoxes.lean` from the exact version of [#17917](https://github.com/0thomas/left-to-solve-biology/blob/a350c4ea4b1d750a308d8e3a6c6e1b6907de9fe6/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-4.md). Run the `--records` extraction in [#18088](https://github.com/0thomas/left-to-solve-biology/blob/46e905f72626794788675713de02700fdc277f65/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-5.md) to obtain `lean5/`. Save this note as `note8.md` in the same directory. Check all source text before executing it. The next block uses exclusive creation, checks all 20 older modules and extracts the additional files with their expected digests.

```sh
set -eu
python3 -I - <<'PY'
from pathlib import Path
from hashlib import sha256
if not __debug__: raise RuntimeError("Enable assertions.")
old={'AASAnalytic': '6886dc5dac52456c8bc7b72dda335de4d3f150c9a561f1ffdefcfcaeeffa8039', 'AASCharts': '2a9eff1395aca369df9a8c36cd261530a4c67a7012fa377cd13d029cf82b7a01', 'AASCoverTests': '42455f328946fb205c1a8b77274b39b5a931fbc4696949258082fc86621c58f8', 'AASEventTests': '1a70e3eecf2c1371ff213bff601f86c50428efa7e63bca128fe6496ca89008d9', 'AASFlow': 'fb012517e05a174881eb4bbc2516643429332b0f075cc910306b4cb239b8527e', 'AASGrid': '86799cc4a99cc688558ec0adc1f0461ca337ebd57f387ca69c99819a990cbf23', 'AASLines': '29bee281ce7774cf13edb2c88adbc21acf09e639beb3a8c0a34a4fe77bf49a5c', 'AASLocalTests': '96344ddc37258388da3557f12b32a9e2baf083e3e72c1e182a723ce16551924d', 'AASModel': '43984c0f026e5503c84cb5d9a600229821e5835ec616fceff7994d1b2906d11b', 'AASOutputs': '0e7132f9c53ebd1880802cd6d9bd009dde256f88d4ea58c03f3759c45843ebdf', 'AASPeakTests': '65c5263fc5525650420f630a9c2df476645e14bc18a5e809d769a3a52d40f7f8', 'AASRecords0': 'd64cc48c26de761ff931266b7fa289f1ed3ac73ee5feee2a30654e331e6cb4ef', 'AASRecords1': '6a191fe331286bef57de81a93978cdff056dd9331cb74e451ce21d0f3831647d', 'AASRecords2': '3f16079bc008501afd0a76d519e9939828d0acb868ac01e59d05787316c3c8d0', 'AASRecords3': '4168cea1952e87bb67d2fc0672d80a2444fa712e2855b306eccf41fb9573d00c', 'AASRecords4': '28b7feeb52012a9566d50015c248fcb4b50df9af6431f961dc018731502b591c', 'AASRecords5': 'a342948d21fe2e462e31e66d03922069306b0a0d82e7a150613aa93a0e7d29b0', 'AASRecords6': '779a49c495211ff0639b2d6ef50826f12fd7496b2b61fcbbae38e427c9b880a0', 'AASRecords7': 'd4ad4c24bbdc04626b3169f2a10a16e94677a98aaebd35b4f7653aca38e73905', 'AASReduction': '172c0e20e7a93cd24fd04e225bd0c4e3a82054e3ecef10ca0d583eebbe8e69d5'}
new={'results/AASExtrema.lean': '068f37af30f820ef646b306e2ed633f1f8b17b23dfcf015212362a04220204d4', 'results/AASProgram.lean': 'e29de096b7931f598bb98df27a69b3cb561361f60bfee0fe5bcf0e5683003b17', 'results/AASReturn.lean': '2211f39f203dc7456a2f092e4a536edab57f1e21d1c559bb926f7a8baa025afa', 'results/AASMatrix.lean': '1b76c591e18b137b531d6bb26eeed5de3d0f97149a9c9fae670f09f776638636', 'results/AASSeries.lean': 'b0834b203bf0f1eba47c1cbbb2065941fc82bd5331375b37b61ef1736244e1bf', 'results/AASRun.lean': '3d33b99f19edf70bceac194a290a097978d019d673c68d87f5e172ef2fd68434', 'results/AASReplay.lean': '5f1b6a93ec9c19cc422b21c8dff76589cc87c0e12ab6c2c96df599ad48b93f6f', 'results/AASCalculation.lean': '82cfcc6a499b07184dd9b59d54f563aabc1d96e9dd8f0d5a8d5853cccd7a79dc', 'results/AASFast.lean': 'c26be1a1722386ce0cf5db82e3b1a61e538d9a6e41c246d5914c18bbf60fb376', 'results/AASSingle.lean': '0d05adba85f736348627a5b42dee2239259acd09577b0d77a6c592fc88910fcd', 'results/AASGuard.lean': 'b340498231af9c1337c3af872819722d1d5b37bad21b6c318ebb7a14aa7b19a9', 'results/AASBoundary.lean': '66bdec19a7eea7cfd22d777e07915043cc0a40356881dc69c57e07545c3f4736', 'results/AASStream.lean': 'b326ca9ba8abc0892c56886e8d321bd8505cedae0af253f8b7c3e5c8e9e6d1ee', 'logs/dyad2.sha256': 'e7741352cc2ac98ebdb01421b1100538713d6da7e0467795f16bbfecd905718f', 'verification/reference.json': '1c428ad3f88bf9ba8d68ebe4e182f2d8b925912c1e1a02a364225d4044daa153', 'verification/replays.py': '2536749711c77802bbe72f3ed8da401593f132995cbc72f5ce3760ccf61360d0', 'verification/audit.py': '852a2fb7dc3fd77fb5cf9599d0e17afa59c1c15c165cb07e49781bd164216bb9', 'verification/partitions.py': 'e8b981b9e94fa24b6fb9919010ca74fa3376a4ecf0aa1e5e51750f205a2a364f', 'verification/models.py': 'ed46f9b6983a97fa09f664af402802fadbf54d521605bdb2567267ba1816df92', 'verification/records.py': '4ef0e6d11e5579816bee0a2f943eda37accc36eb8b9e2160cc27c2f9cd50fd3c', 'verification/output_audit.py': 'a1c9b7f7fd32ab0919b47684bce9efab32e47696e66cbeae160e59f5242637ff', 'verification/extrema.py': 'ddb9f957f943afeded5ce6df6f33f5097664bf1fce63c7cdb7fa9c3eb8b350d9', 'verification/second/arithmetic.hpp': '2e7cbf15d0ec2bcb95f5120c86cb25d0944a45377078acbcea77d9ba341cbffa', 'verification/second/arithmetic_test.cpp': 'faa737f0de9aa7c5a87a7e9e24d3e2f1479270b96e3560ff5eae4efee124f7c1', 'verification/second/arithmetic_test.py': 'e1b7b429c55db82a9b5a0dab89f3b671c5e7670f8a1804402f378bf70356a579', 'verification/second/charts.hpp': 'b226f9b287a45080511f0babb1a8d196da91d35e3043bbfe2390fa2bd31fbdc6', 'verification/second/compare_inputs.cpp': '31e7c447d2c82fe1b9774f0d786d97013d2fb327bc4368b5a98c0ea0aeb649e1', 'verification/second/comparison.hpp': 'a0b99c150c1706f9dadd138e0afc2f614384dc68c753bf1c1afbd24f86206b61', 'verification/second/paths.cpp': 'd36c9a7c0dba7694a2d53db5e9250b200f1c8321c47076e3b724cce9c54e8057', 'verification/second/paths.py': 'a76ae885886093f40f9e5740c97c400d47bbd143c0ee1bed443ff587797aa4c0', 'verification/second/polynomial.hpp': '446bf0845026e9dd07b6a34b72e17760ec45f52972398723dfe8c217b0808ebf', 'verification/second/replay.sh': 'a8874b3156f685c8000fae8d8d510929e6b82290c8db4fa61a345aa0794dd913', 'verification/second/residual.hpp': 'ed898b42cc4488eefd77e1da9391e42fbdfd47aa1370fcaddcc05a4838e24cb0', 'verification/second/terminal.hpp': '34e9e5194dbe3d89c04c2a060b769243f48d73a41783ff2c5f6dfff254689cbe', 'verification/second/verify.cpp': 'eec93677d2c31b25bf0181bbad12be2b6d9f80af8470306ce0f88752e8b1005e', 'verification/second/verify.py': 'f02d77fed978c9b2fe24a1b55d59942b52293b64cc778f5a2fb7637afb9f14b2', 'verification/native/Check.lean': 'f0da8cdf76c8c263c01d583ce1318ba1cd0e350e6c62f4e1333464c0382a87be', 'verification/native/Frames.lean': '15911b8f11a5f0febaffb8311413c95e55b5a2721ca0efcea3e4e2b8c48bbd2c', 'verification/native/Once.lean': '23d6b2b3729fa246ad636620ea0585433df1edd15906a53c8df306c896bc2ce8', 'verification/native/build.py': 'be4a0b2e494276eba6d22adc76605514c0f0ae77f5c97ffd0160a7aab11ee9d8', 'verification/native/check_logs.py': '2cdba4faf6e6f2e69be71532cb3874b9b1a7b0a9ef4db19a8712bee3fb1c8dd1', 'verification/native/frames.py': 'c8a5a2780e7261fdcfd04259d7ee5ce04ddb4a882d2bdbb2f3a4698b5006988f', 'verification/native/negative.py': 'f37f04db41b3979472849a201a94b7e98fca741b4029efda5c0e508d2ae5c8c3', 'verification/native/replay.py': 'bd9cb75a07bef51e244fafeabb9c577f97218ce34bc515efdf137d72ac774d2c', 'verification/native/run.sh': 'c0863746dbbf8eb6339886d6c1fbb04aefc2598b5d5e01a8ee78b860125ae444', 'verification/native/transport.cpp': '2b31cfeb067eeba25662bc19b5f7906702237c7f28ede754fc776c641e782d0e', 'verification/native/transport.py': 'cc94b76b144ad8c555d52de0115a4d2f77bbafb34cce4329909eebd6f81c4080', 'verification/full.py': '4f42556591dd5da306f901bccc9fe9f7e0a1792eecb1543aa52ca08cc633589b'}
note=Path("note8.md").read_text()
def block(k):
    return note.split("### File "+chr(96)+k+chr(96)+"\n\n"+chr(96)*3,1)[1].split(
        "\n",1)[1].split("\n"+chr(96)*3+"\n",1)[0]+"\n"
def check(name,data,h):
    assert sha256(data).hexdigest()==h,name
def save(k,data):
    target=Path(k)
    assert not target.is_absolute() and ".." not in target.parts
    target.parent.mkdir(parents=True,exist_ok=True)
    with target.open("xb") as f:f.write(data)
for name,h in old.items():
    data=Path("lean5",name+".lean").read_bytes()
    check(name,data,h)
    save("results/"+name+".lean",data)
for k,h in new.items():
    data=block(k).encode("utf-8")
    check(k,data,h)
    save(k,data)
print("Rechecked",len(old),"modules from note 5 and extracted",len(new),"new files.")
PY
sha256sum -c logs/dyad2.sha256
```

### Check the proofs

Use Linux with the pinned biology checkout available at `biology/`. A symlink to a prepared checkout also works. The recorded version is [40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`. Prepare the Mathlib cache before the following Bash commands. The records account for most of the time and memory. This loop is independent of every numerical replay below once the sources have been extracted.

```bash
set -eu
src="$PWD/results"
build=$(mktemp -d)
(
  cd biology
  export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
  for m in AASPeakTests AASFlow AASAnalytic AASEventTests AASGrid AASLines \
      AASCoverTests AASLocalTests AASModel AASRecords{0..7} AASOutputs AASCharts \
      AASReduction AASExtrema AASProgram AASReturn AASMatrix AASSeries AASRun \
      AASReplay AASCalculation AASFast AASSingle AASGuard AASBoundary AASStream
  do
    echo "$m"
    lake env lean -t0 -j1 -DElab.async=false -DautoImplicit=false -DrelaxedAutoImplicit=false \
        -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
)
```

The first 20 modules have 433 axiom reports and the 13 new modules have 277. Every report should use at most `propext`, `Classical.choice` and `Quot.sound`. Read the resulting theorem types, including the premise of `wide_of_calculation`.

### Check the combined statement

For a single conditional theorem covering both sides of the very same threshold, use the optional combined build. Run the extraction of [#18198](https://github.com/0thomas/left-to-solve-biology/blob/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md) in this directory to obtain `onset/AAS.lean`. The following code keeps both earlier extractions intact. It replaces the lower-only base module with that complete proof, changes the specialization of the final theorems, and verifies all 34 resulting sources against their hashes. The 585 output records are unchanged.

```bash
set -eu
python3 -I verification/full.py
src="$PWD/full"
build=$(mktemp -d)
(
  cd biology
  export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
  for m in AAS AASNewton AASFlow AASAnalytic AASEvent AASGrid AASLines AASCover \
      AASLocal AASModel AASRecords{0..7} AASOutputs AASCharts AASReduction \
      AASExtrema AASProgram AASReturn AASMatrix AASSeries AASRun AASReplay \
      AASCalculation AASFast AASSingle AASGuard AASBoundary AASStream
  do
    opts=(-j2)
    if [[ "$m" == AASRecords* ]]; then opts=(-j1 -DElab.async=false); fi
    lake env lean -t0 "${opts[@]}" -DautoImplicit=false -DrelaxedAutoImplicit=false \
        -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
  LEAN_NUM_THREADS=1 lake env leanchecker --fresh --verbose AASCalculation
)
```

Read `AGlob.Basin.aas_of_calculation` in `full/AASCalculation.lean`. It has exactly one hypothesis, `calculation = true`, and concludes

$$
\exists M,\ \mathrm{IsHopfThreshold}(M)
\ \land\ (\forall N,\ M\le N<\delta_V\Rightarrow\mathrm{StableRegime}(N))
\ \land\ (\forall N,\ 0<N<M\Rightarrow\mathrm{PartB}(N)).
$$

The 34 combined modules request 785 axiom reports. In `full/AAS.lean`, `AGlob.Basin.aas` handles stability through equality and the entire interval $0.0008164\le N<M$ without any computational premise. The extra modules are needed for the implication about $0<N<0.0008164$.


### Recreate both independent enclosure runs

Use Python 3.11 or later with assertions, GCC 14.2 or equivalent, and the Clang bundled with Lean. The second program uses Clang's signed `_BitInt(256)` extension with libstdc++ headers. Use Bash in the same directory. The programs will create intermediate data inside the indicated fresh directories.

```bash
set -eu
export JOBS=2
export CXX="$(cd biology && lean --print-prefix)/bin/clang"
bash cert/replay.sh > logs/dyad2.log
python3 -I verification/audit.py
python3 -I verification/partitions.py
python3 -I verification/models.py models --all --jobs "$JOBS"
python3 -I verification/records.py models
python3 -I verification/output_audit.py models --table logs/extrema.json
python3 -I verification/extrema.py
bash verification/second/replay.sh models times > logs/second-replay.log
python3 -I verification/replays.py --stage second
```

The final command checks normalized hashes of the first results, the extrema, the schedules and the second results. The summaries should show all 115 jobs, 30,406 returns and 1,911,518 steps. A partial computation does not imply the conclusion.

### Compiled Lean tests

The computational drivers do not run inside any Lean proof. `build.py` compiles the generic code, omitting only the fixed lists of 585 records and the final specializations to these lists. The standalone proof loop above includes those lists. The driver uses its own argument checks and compares all supplied centers and radii at integer precision. The fast replay needs the cached C files of the Mathlib dependencies.

```bash
set -eu
export JOBS=2
export CXX="$(cd biology && lean --print-prefix)/bin/clang"
python3 -I verification/native/build.py native-bin --jobs "$JOBS"
bash verification/native/run.sh models times raw native-bin logs
python3 -I verification/replays.py --stage frames
python3 -I verification/native/negative.py models times raw native-bin/Frames
```

For the additional full integrations in compiled Lean, allow several hours on a machine with four CPU cores. Run in an empty working directory for the optional checkpoint files, or omit `--save checkpoints` to disable resumption. A one-return smoke test can be made with `--limit 1`. Run the final two commands only for the full selection.

```bash
set -eu
python3 -I verification/native/replay.py models times native-bin/Once \
    --mode both --jobs 4 --save checkpoints > logs/direct.log
python3 -I verification/native/check_logs.py models times logs/direct.log
python3 -I verification/replays.py
```

The public test program `Check` evaluates `Fast.generate` and `Fast.review` separately. `Once` uses the single-pass theorem. Both are included so that representative returns can be compared on the two paths. The selected direct cases have no role in the proof of coverage. The complete independent enclosure calculations are essential to the argument for the lower interval.


### File `results/AASExtrema.lean`

```lean
/-
AAS. All section tests on the 103 output envelopes for the 29,821
noncontracting leaves, from the exact records of the integer calculation.
By @0thomas with Codex (GPT-6). Companion to desk #17917.
Full-range part (b) remains conditional on delivery of integration data.
-/
import AASReduction

set_option format.width 180

/-! Dyadic extrema of the four noncontracting output models. Each radius and inequality is inclusive until the final strict tests. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

structure Envelope where
  beta : ℕ
  al : ℤ
  ah : ℤ
  s : ℤ
  t : ℤ
  rl : ℤ
  rh : ℤ

namespace Envelope

def span (n : ℕ) := IB.point ((n:ℤ)*1000000000000)

theorem span_hold (n : ℕ) : (span n).holds (number n) := by
  norm_num [span,number,IB.point,IB.holds,baseS]
  constructor <;> linarith

variable (x : Envelope)

structure bounds (P : Output) : Prop where
  lower : value x.al ≤ low P.a
  upper : high P.a ≤ value x.ah
  leftS : -value x.s ≤ low P.s
  rightS : high P.s ≤ value x.s
  leftT : -value x.t ≤ low P.t
  rightT : high P.t ≤ value x.t
  ratioLow : value x.rl ≤ low P.ratio
  ratioHigh : high P.ratio ≤ value x.rh

def fits (y s t : ℕ) :=
  decide ((IB.num 0).h < (dyad x.rl).l ∧ (dyad x.ah).h < (span y).l ∧
    (dyad x.s).h < (span s).l ∧ (dyad x.t).h < (span t).l)

def small (r : Row) :=
  x.fits 7250000000000 (r.s*10^6) (r.t*10^6) &&
    decide ((IB.point 1000000050000000000000000).h < (dyad x.rl).l ∧
      (dyad x.ah).h < (ampLim r.hi).l)

def large (r : Row) :=
  x.fits 7250000000000 (r.s*10^6) (r.t*10^6) &&
    decide ((ampLim r.lo).h < (dyad x.al).l ∧
      (dyad x.rh).h < (IB.point 999999950000000000000000).l)

def layerTest (l : Layer) :=
  decide (l.base ≤ x.beta) && x.fits l.d.h l.d.s l.d.t

def allowed := layers.any x.layerTest

variable {x} {P : Output} {y s t : ℕ} {r : Row} (b : x.bounds P)
include b
theorem fits_of_enclosure (check : x.fits y s t = true) :
    P.positive ∧ high P.a < number y ∧ P.sides (number s) (number t) := by
  simp only [fits,decide_eq_true_eq] at check
  obtain ⟨z,a,u,v⟩ := check
  have us := ordered (dyad_bound x.s) (span_hold s) u
  have vt := ordered (dyad_bound x.t) (span_hold t) v
  exact ⟨.inr ((ordered h0 (dyad_bound x.rl) z).trans_le b.ratioLow),
    b.upper.trans_lt (ordered (dyad_bound x.ah) (span_hold y) a),
    (neg_lt_neg us).trans_le b.leftS,b.rightS.trans_lt us,
    (neg_lt_neg vt).trans_le b.leftT,b.rightT.trans_lt vt⟩

theorem wide (h : Good r)
    (test : x.fits 7250000000000 (r.s*10^6) (r.t*10^6) = true) : P.wide (r.band h) := by
  have d := fits_of_enclosure b test
  rw [num_top,num_side,num_side] at d
  exact d

theorem increasing (h : Good r) (test : x.small r = true) : P.growing (r.band h) := by
  simp only [small,Bool.and_eq_true,decide_eq_true_eq] at test
  have z : (IB.point 1000000050000000000000000).holds 1.00000005 := by
    norm_num [IB.point,IB.holds,baseS]
  exact ⟨wide b h test.1,(ordered z (dyad_bound _) test.2.1).trans_le b.ratioLow,
    b.upper.trans_lt (ordered (dyad_bound _) (amp_hold _) test.2.2)⟩

theorem decreasing (h : Good r) (test : x.large r = true) : P.falling (r.band h) := by
  simp only [large,Bool.and_eq_true,decide_eq_true_eq] at test
  have z : (IB.point 999999950000000000000000).holds 0.99999995 := by
    norm_num [IB.point,IB.holds,baseS]
  exact ⟨wide b h test.1,(ordered (amp_hold _) (dyad_bound _) test.2.1).trans_le b.lower,
    b.ratioHigh.trans_lt (ordered (dyad_bound _) z test.2.2)⟩

end Envelope

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A checked envelope above its left parameter endpoint reaches an entry rectangle. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Envelope

theorem enter {x : Envelope} {P : Output} (b : x.bounds P) (check : x.allowed = true)
    {β : ℝ} (p : number x.beta ≤ β) : P.enters β := by
  obtain ⟨l,h,u⟩ := List.any_eq_true.mp check
  simp only [layerTest,Bool.and_eq_true,decide_eq_true_eq] at u
  obtain ⟨pos,high,offsets⟩ := fits_of_enclosure b u.2
  have v := (num_mono u.1).trans p
  refine ⟨pos,?_⟩
  simp only [layers,List.mem_cons,List.not_mem_nil,or_false] at h
  rcases h with rfl|rfl|rfl|rfl|rfl
  · left
    norm_num [l1,number] at v high offsets ⊢
    exact ⟨v,high,offsets⟩
  · right; left
    norm_num [l2,number] at v high offsets ⊢
    exact ⟨v,high,offsets⟩
  · right; right; left
    norm_num [l3,number] at v high offsets ⊢
    exact ⟨v,high,offsets⟩
  · right; right; right; left
    norm_num [l4,number] at v high offsets ⊢
    exact ⟨v,high,offsets⟩
  · right; right; right; right
    norm_num [l5,number] at v high offsets ⊢
    exact ⟨v,high,offsets⟩

end Envelope

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Output extrema on the two outer strips of each band, transfer boxes, minima and upward crossings. All but the first coordinate in each envelope are in units of 2⁻⁸⁰. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Plans
def belowLimit (r : Row) : Envelope :=
  if r.left = 87899000 then
    ⟨878990000000,-42113687733637110241,73257654769342866003555,64876608311588894643,7744453058749607530,1209411391790500888712679,1212137841932311379194031⟩
  else
  if r.left = 87905000 then
    ⟨879050000000,-57308580414895259507,79583376436811229420105,74159230628882462446,9092097754725712647,1209527204740413775050838,1212832461918018579101128⟩
  else
  if r.left = 87915000 then
    ⟨879150000000,-80133634524082695888,89218618239048634973546,88537800394330465036,11695911731326691887,1209721097557815468112224,1213837483315609011199168⟩
  else
  if r.left = 87929000 then
    ⟨879290000000,-119943133115576791986,101377185842331544765270,107904585498254379397,16407641062675189395,1209991791812072281931658,1215331386851783240529810⟩
  else
  if r.left = 87950000 then
    ⟨879500000000,-185435684541504634575,117586150867265935036179,138087156917775710751,26606672180676024394,1210397012010731908320057,1217494936758256417616833⟩
  else
  if r.left = 87980000 then
    ⟨879800000000,-313782098073365314048,138016648130372817023002,191362514471598550171,51074301727973662155,1210728673962350990102965,1220680631807922723991495⟩
  else
  if r.left = 88020000 then
    ⟨880200000000,-464453421442824289533,161990674101202116610711,290135847578850982479,106116043968741612894,1211481712633605413339343,1224443799050292828547977⟩
  else
  if r.left = 88070000 then
    ⟨880700000000,-767128727254391225720,188814265198378804870014,490603247391163433976,230753510648112878282,1212396971039191997972070,1230249472698216766527586⟩
  else
  if r.left = 88150000 then
    ⟨881500000000,-388887455105891338362,225318407908847650510175,130546483893970265101,23552709095806291531,1214198377835757299788716,1233327403621176722147534⟩
  else
  if r.left = 88250000 then
    ⟨882500000000,-694172338465625883240,267200452635002009038113,183225065919412625692,47225615545579796930,1215892074663614776528489,1243115393905318851034779⟩
  else
  if r.left = 88400000 then
    ⟨884000000000,-1113879388628798453768,323180863424634206187598,300438992029999920488,113625996474585460531,1218870218069937183544090,1256072373393337622440863⟩
  else
  if r.left = 88600000 then
    ⟨886000000000,-1974678442907955151947,391398638163007846885915,604845759874840025273,309601717965939167208,1222779135364046177018921,1275802251348423409167906⟩
  else
  if r.left = 88900000 then
    ⟨889000000000,-1376565833704391293658,484471387716227430432369,801517370561020420490,425587271159255580618,1228575079072040036388777,1297253256158936350216619⟩
  else
  if r.left = 89300000 then
    ⟨893000000000,-2213073909666172220152,593623419817855738307354,253919562284431746428,90617767648117238265,1236712536914492936153983,1330260024442857916896684⟩
  else
  if r.left = 89800000 then
    ⟨898000000000,-3359577925200003017011,726597501122422902671434,495983468851239199745,250449626122270658631,1246731510317514246670554,1371578311637779542718235⟩
  else
  if r.left = 90400000 then
    ⟨904000000000,-5619031581080616118215,886846042906650108287578,1237190007970050137902,773963657010217864181,1258085011111993076413900,1430057172385112539887633⟩
  else
  if r.left = 91200000 then
    ⟨912000000000,-4293329875122636388529,1094018791753027092469484,1552928886131926927129,791668107634435379027,1274144664671289334545277,1502414793825058482603450⟩
  else
  if r.left = 92200000 then
    ⟨922000000000,-6957891204285996367377,1368495830432667112462877,554444276036892950720,284832877175881802988,1292958600221423886188782,1602720568629404879928907⟩
  else
  if r.left = 93400000 then
    ⟨934000000000,-9933753110609060865042,1707993416153270804540724,1460912822945502790857,848743119630202702230,1314267899595931546602584,1714525515926086716761638⟩
  else
  if r.left = 94600000 then
    ⟨946000000000,-5405993386329479845800,2088374101920043722734558,673780364513739469984,166824327431467899780,1317673385964773985519253,1812318767767948610914956⟩
  else
  if r.left = 95600000 then
    ⟨956000000000,-7322752308837436029590,2474228618629876888289720,1804391433626078284153,529686487949206718693,1314557003430954720276611,1925634334221940150346302⟩
  else
  if r.left = 96600000 then
    ⟨966000000000,-8570146531990955941367,2866651545503045335861759,2428882771273634609936,728575640636715492997,1317148676340688747563576,2026397986868772257441841⟩
  else
  if r.left = 97400000 then
    ⟨974000000000,-9601964359795640520806,3228107513303292170635096,2979377616180445753991,881470517962439858528,1304445940311035719081142,2109663264419806928275882⟩
  else
  if r.left = 98000000 then
    ⟨980000000000,-4024480120147711232704,3551316135215538126463016,2944463089496474511872,1034636362579015803808,1303669366844796628315860,2184926825505287102221056⟩
  else
  if r.left = 98500000 then
    ⟨985000000000,-4909172025011264750834,3954461708245457613008494,2421440017614171318603,539876320131396427835,1294504348359845460605169,2259810253903676140161943⟩
  else
  if r.left = 99000000 then
    ⟨990000000000,-4927021010595365047724,4309675038083646852013169,2434513598440383615217,734247313305038776638,1291750647809343110879747,2312521069280378833367049⟩
  else
  if r.left = 99300000 then
    ⟨993000000000,-5169410794132292692348,4604904550574461035896605,2300866438688552824008,564463422544722389842,1288449280811721107377050,2349590818325629483360728⟩
  else
  if r.left = 99500000 then
    ⟨995000000000,-5945819969833486393783,4974976812921301639244054,2921058746265178039723,570630514998897077311,1289347289169387465186175,2389135727059777527076465⟩
  else
  if r.left = 99700000 then
    ⟨997000000000,-6230137308312099288716,5268856883695417707240770,3097275816266682630137,585214484760678453017,1280940246803809112247127,2408496503839082575729007⟩
  else
  if r.left = 99800000 then
    ⟨998000000000,-6984046282390457768750,5659353674044751411788408,2841460011672013466711,519693925872953102256,1280856608936282959907220,2429372435735212164255896⟩
  else
  if r.left = 99900000 then
    ⟨999000000000,-7658954631874421277932,6012332316478396550125331,2509734548663142471492,472812671798045103160,1276313835306937801583846,2441388675452933582778971⟩
  else
  if r.left = 99950000 then
    ⟨999500000000,-8421084463268703396758,6373845591104133835305961,2289712381230406280576,662434591451503093576,1272041658883718962868876,2448574385965352860788175⟩
  else
  if r.left = 99980000 then
    ⟨999800000000,-9243270671796163393534,6616046188295868392295315,2019570138217134364922,936709155904906340908,1268463503119614720325246,2450243728561697801362542⟩
  else
  if r.left = 99990000 then
    ⟨999900000000,-2748042435457865327774,6799527013556730593680234,2539693486035528103642,884231766134911939076,1265560344497723892562188,2450553351182684489876232⟩
  else
  if r.left = 99995000 then
    ⟨999950000000,-2892712459960504676612,6971709999123960994367782,1644560878649732456853,762384120077607222795,1262513477110250265280486,2448914395486580063298909⟩
  else
  if r.left = 99998000 then
    ⟨999980000000,-3040807325856490003260,7081367105141130037304024,1554370803055742504081,900639919545162083426,1258231811261984802386399,2448774566628405083198551⟩
  else
  if r.left = 99999000 then
    ⟨999990000000,-3124495196203213454303,7148235128170845199906335,1678406084508110718412,802543609274054104894,1256246861620870227837487,2449190286458648303050890⟩
  else
  if r.left = 99999500 then
    ⟨999995000000,-3183207395269124483089,7197198184364651888667164,1776591124695143359384,853382107453057637996,1254414775823483141276905,2449423466535606307499833⟩
  else
  if r.left = 99999800 then
    ⟨999998000000,-3228477801700483223707,7222939592090269644093304,1856212508761409404610,894549188154511162823,1252874378490771648499732,2449550990839510920244104⟩
  else
  if r.left = 99999900 then
    ⟨999999000000,-3246497845528203666334,7234883124067718607623509,1888601046562211719127,911282634717469340489,1252161290094376093787866,2449597833118561549334637⟩
  else
  if r.left = 99999950 then
    ⟨999999500000,-3256374866184245768832,7244606527487335909692565,1906372654504394208814,920462570189385954247,1251737781260014006825746,2449626824876880798178614⟩
  else
    ⟨0,0,0,0,0,0,0⟩

def aboveLimit (r : Row) : Envelope :=
  if r.left = 87899000 then
    ⟨878990000000,115208468759028221401979,1762325341502100199067294,325599668234088177559,109209709767736506389,242981323519362767062785,1208748523194515979819297⟩
  else
  if r.left = 87905000 then
    ⟨879050000000,129027712612008592832586,1763223942291062005069576,314257543567399589387,106287901709973446424,243055448756001689508149,1208530744516885790083374⟩
  else
  if r.left = 87915000 then
    ⟨879150000000,146385764383709019020506,1764483304094950248446187,313381202320295781672,102618748147589528740,243179200289336875561028,1208228447613770666449798⟩
  else
  if r.left = 87929000 then
    ⟨879290000000,169429321507164623899807,1766375243066259098921143,312233065393745319336,98196480147546743380,243352535434685814270291,1207778655132271394382513⟩
  else
  if r.left = 87950000 then
    ⟨879500000000,198091022816321750040025,1769084058331759243491445,310522950582889861655,93013167159894146463,243612975450672603007521,1208412776919119490132653⟩
  else
  if r.left = 87980000 then
    ⟨879800000000,231575102065298796302221,1772778331269578374756485,945354188106198674765,308195639782288161666,243976053334388726364066,1207754817735622631293395⟩
  else
  if r.left = 88020000 then
    ⟨880200000000,268495431677813890109123,1777324862841077835225325,847845489339910004812,273680345187545863712,244475078311917299106990,1206635613841341721762265⟩
  else
  if r.left = 88070000 then
    ⟨880700000000,319111830354110523105486,1784641205229476860185656,990861126076696482226,477318836493429688984,245099723721288377190858,1208745553357002568084246⟩
  else
  if r.left = 88150000 then
    ⟨881500000000,375431349040822838303549,1793859944914878071947203,876047066004413094138,393932253929716032852,246106938036852007573118,1206163435984101773741780⟩
  else
  if r.left = 88250000 then
    ⟨882500000000,448488904269657630426781,1807923078757701948571978,1793275655114170435705,636446772776857852471,247369289353892499665508,1202793784429551310634670⟩
  else
  if r.left = 88400000 then
    ⟨884000000000,535003061189168665616615,1826864665022070359881432,850498497996493169729,283276485012008754525,249291509602899039108934,1195672206113814919041574⟩
  else
  if r.left = 88600000 then
    ⟨886000000000,644904820174100681466338,1855935631466163447134683,1299865344690444471505,451152342696633595073,251885811838258420663066,1191787551537828720004332⟩
  else
  if r.left = 88900000 then
    ⟨889000000000,774966089719716168215222,1895987605914274497522356,877297151499018592556,305075125390935756126,255868544595913003581776,1183094799011781123901563⟩
  else
  if r.left = 89300000 then
    ⟨893000000000,919792883057504895749316,1948362911368432793959627,628902826228839881899,232660221569303482280,261418757035158580545038,1173290891784699231084003⟩
  else
  if r.left = 89800000 then
    ⟨898000000000,1078143624478797085416264,2014653707576314771688483,619135794103802222475,199797334677630940450,268644754901573338891054,1161850219071865638327769⟩
  else
  if r.left = 90400000 then
    ⟨904000000000,1265595758902930146780133,2109816055684298424193980,781197970003078315518,220500866793913210602,277775592854947293099024,1148104761567657447886438⟩
  else
  if r.left = 91200000 then
    ⟨912000000000,1484980757226305221533139,2241560551142605101426859,1049766326833272713831,288883140270297801591,290912957831534360160452,1132090653428277726674660⟩
  else
  if r.left = 92200000 then
    ⟨922000000000,1738166387966743162854102,2423107692904345547903611,1846686331295884583989,534074787767841879354,309031191290164131256110,1114491096972753037768033⟩
  else
  if r.left = 93400000 then
    ⟨934000000000,2013599890184567669578028,2638883056816288788915956,2653488215653260793594,811178346797330053448,334114302148137485058858,1103818552632574929996485⟩
  else
  if r.left = 94600000 then
    ⟨946000000000,2290729622011424378650098,2855497798176852751754405,2624381950760536489649,771216893465612069742,363815455646401428910863,1106163418105731816783904⟩
  else
  if r.left = 95600000 then
    ⟨956000000000,2562940382725586862846935,3121765473503958856012253,1211205083841730060611,311245567451821593570,393748017511810608219060,1109634263206016700641956⟩
  else
  if r.left = 96600000 then
    ⟨966000000000,2875576533666794419288560,3389949827962258901646711,990952586742263787561,249652550515407722933,430475868552219120688904,1113792200751025588822140⟩
  else
  if r.left = 97400000 then
    ⟨974000000000,3180252526483195264733195,3642631289036668408517592,2057407268587558186965,497251842802401678764,467487700838606441227327,1117823853912237972879339⟩
  else
  if r.left = 98000000 then
    ⟨980000000000,3461803157400524681971752,3907998015682686310682913,2182198614988702396526,513776801429649279853,502334998692586577196995,1121977647632950698838294⟩
  else
  if r.left = 98500000 then
    ⟨985000000000,3747099512850220330426976,4260637122811695488029925,3076412997199292159791,702983989643192525576,538934697099175768688784,1127570614888795196592795⟩
  else
  if r.left = 99000000 then
    ⟨990000000000,4128562677443250742215493,4550033052901538260396135,2216166397435242105313,479385149771973654354,587580976301623477201709,1131386809695091218621126⟩
  else
  if r.left = 99300000 then
    ⟨993000000000,4437493825843748056918646,4805467749211113374570754,2683864992008784450179,543430472367709656243,627500448128294944134849,1134587120218340579962354⟩
  else
  if r.left = 99500000 then
    ⟨995000000000,4723075519147917707750975,5161871706628762665446022,683055081097576916499,117627806724884561630,662739838526103791421582,1138757786386793088915927⟩
  else
  if r.left = 99700000 then
    ⟨997000000000,5073581943109150539892254,5419248167767305951438527,2719634157139932015738,511297331353500629973,711897101321334394833142,1142099473678175096628414⟩
  else
  if r.left = 99800000 then
    ⟨998000000000,5358535652253551022006391,5811227959729617983101532,2317763758022207040980,418590062254104017548,747390539601617238127995,1146140909457235229635928⟩
  else
  if r.left = 99900000 then
    ⟨999000000000,5759165237141142170992968,6148848074244326876757886,1830500613631087322516,323661624855107559094,801470653668684374723175,1149421943376223356788954⟩
  else
  if r.left = 99950000 then
    ⟨999500000000,6100776321363245080751833,6523283298515256330255110,1119800643132590263700,188270762552244430392,848022311676760925074016,1152929989984071390097012⟩
  else
  if r.left = 99980000 then
    ⟨999800000000,6477701667909136505593329,6759758784600595119256782,1284952222203274562208,189909747840205053796,899667563464275887116284,1155453483995361338060214⟩
  else
  if r.left = 99990000 then
    ⟨999900000000,6711332521236765494128798,6961299467777480369338849,1269090260956777759538,176022494187185508853,932240552811279294607575,1157816714760514263642389⟩
  else
  if r.left = 99995000 then
    ⟨999950000000,6905764082483072409906983,7179963778026386963614426,1679379917337985208525,233173376793681579997,959993344481650212775151,1161054329439156118944721⟩
  else
  if r.left = 99998000 then
    ⟨999980000000,7104598211354277625572524,7311988783675804904180674,1335404282428890269841,167459286988562072743,990006967114655555116448,1163218684646165948392927⟩
  else
  if r.left = 99999000 then
    ⟨999990000000,7208538957323999090472347,7416387922448606043099132,1702918282365428495175,223318511512348787305,1008121200436990932634792,1165454824755222753326148⟩
  else
  if r.left = 99999500 then
    ⟨999995000000,7287872788654561627963015,7513681961613554079273524,1756432321343480974978,226278390671984302751,1022350798355888498389115,1167418166045523977962766⟩
  else
  if r.left = 99999800 then
    ⟨999998000000,7350103383315347725634933,7559860337415021537693500,1560122053918331565953,188706676765738821306,1035474659341806494116314,1168182664218929995502296⟩
  else
  if r.left = 99999900 then
    ⟨999999000000,7374594804655976894642107,7587962629544948116055060,1538900230986363156019,183610189492202739035,1041575628050586891545133,1168677934917325299125443⟩
  else
  if r.left = 99999950 then
    ⟨999999500000,7388577942944238668404183,7621230709198544627137597,1601475843018556905283,191555855976975286484,1045239592475667679930254,1169283845724053801673839⟩
  else
    ⟨0,0,0,0,0,0,0⟩

def transferLimit (j : Job) : Envelope :=
  if j.left = 878990000000 ∧ j.d.h = 2200000000000 then
    ⟨878990000000,-845978925258977437744,1486051965170937772051074,396253330652139605955,157343663854208904878,664277195429517037948276,1226008291955395739543428⟩
  else
  if j.left = 879800000000 ∧ j.d.h = 2200000000000 then
    ⟨879800000000,-2736673029487016550865,1509107870779278034828538,600832470092271328090,311090707014614005718,667058543700581743457375,1245085726240902418634464⟩
  else
  if j.left = 882500000000 ∧ j.d.h = 2200000000000 then
    ⟨882500000000,-6333834666660918180057,1604536165623375113203945,1085097012164373416393,596929443139999515514,675380142871837401743447,1310301190417285831978279⟩
  else
  if j.left = 893000000000 ∧ j.d.h = 2200000000000 then
    ⟨893000000000,-9073837539404202070734,2980653778428144037914347,2543740726169445238455,960381194131392534100,718048901142408241185592,2043636081276983818217351⟩
  else
  if j.left = 974000000000 ∧ j.d.h = 2200000000000 then
    ⟨974000000000,-4835995298083035346577,4651955673490757527894358,3099045490234223198227,1068760021230388760974,1329229299852711908914551,2469428261329731780004043⟩
  else
  if j.left = 999800000000 ∧ j.d.h = 2200000000000 then
    ⟨999800000000,-3028413173292235716953,4688088597573197779330471,1761130824377434399691,684527108302149598297,2067661988701957449926907,2472017137053129574822242⟩
  else
  if j.left = 904000000000 ∧ j.d.h = 3400000000000 then
    ⟨904000000000,1694875649354524039342176,3247560571666180996014181,2651922641615519848748,790600375842242027476,548639673924125432488307,1352105426228840755256158⟩
  else
  if j.left = 974000000000 ∧ j.d.h = 3400000000000 then
    ⟨974000000000,2929057244396615592166892,5858725546857672686978993,3037702211666704818677,611183286224777545331,943168856900377313156191,2112880415072128554490784⟩
  else
  if j.left = 999800000000 ∧ j.d.h = 3400000000000 then
    ⟨999800000000,4552479779200892237354377,6006283389193247932751295,2339497118395787964824,405556855917730941088,1694770370382666361946009,2127516367398339682312634⟩
  else
  if j.left = 946000000000 ∧ j.d.h = 4600000000000 then
    ⟨946000000000,2486062596858671592158216,3327226204208007716056217,2551372774469119698521,741901763302926723025,557154221580546006631711,953999903642809758076048⟩
  else
  if j.left = 974000000000 ∧ j.d.h = 4600000000000 then
    ⟨974000000000,3216408609072496142891693,6354148566032203929192551,2886294179404100055257,575857554561158890421,714538552819704609944641,1719531833098446591225224⟩
  else
  if j.left = 999800000000 ∧ j.d.h = 4600000000000 then
    ⟨999800000000,5773078389437321367785880,6781739211163743188245368,2005370100371431909411,357645815722329990336,1374512881241447205640879,1762007235297835181016961⟩
  else
  if j.left = 980000000000 ∧ j.d.h = 5750000000000 then
    ⟨980000000000,3559584656354470097953524,6485887224533828024868765,2572916128676886912223,497296223136481473080,624924046397113715741744,1379972061922305410364168⟩
  else
  if j.left = 999800000000 ∧ j.d.h = 5750000000000 then
    ⟨999800000000,6328686169833125588170042,7247376556770208729893248,1666576886579318965091,245899532022131071546,1125353971982229362281975,1471532275532674441691029⟩
  else
    ⟨0,0,0,0,0,0,0⟩

def minima : List Envelope := [
    ⟨878990000000,-10998664221850970414289,2654296883832899059313690,23584836630876442231146,8452352373155786674974,981818996895923336296250,4512151953855064883855607⟩,
    ⟨977310625000,2302677273720765677493557,2993671187420244277493238,20224963250037438614764,5928011086489111878208,3865833684622855086393188,4910387939259967804224299⟩]

def upwardLimits : List Envelope := [
    ⟨878990000000,998313095409014784009342,2659405810619599629765905,23964502260132214400658,8381704106691209192056,998313095409014784009342,2659405810619599629765905⟩,
    ⟨924368750000,2266949609964095150895545,4107402174571230206603491,21465797552713246944815,5709146360164843624152,2266949609964095150895545,4107402174571230206603491⟩,
    ⟨969747500000,3569630931387555530540402,5560228202884684571051799,14428221429995322011634,2785615694790454498933,3569630931387555530540402,5560228202884684571051799⟩,
    ⟨984873750000,4933099284572130931356083,6951069378649758505084030,7610129827640148822748,1161353823346602979376,4933099284572130931356083,6951069378649758505084030⟩,
    ⟨996218437500,6736556839408298524814202,8389549115812811251865377,3019808335812078419630,361898122498648932776,6736556839408298524814202,8389549115812811251865377⟩]

theorem progress_ok :
    (rows.all fun r => (belowLimit r).small r && (aboveLimit r).large r) = true := by
  decide +kernel

theorem transfer_ok :
    (jobs.all fun j => (transferLimit j).fits 7250000000000 j.s j.t) = true := by
  decide +kernel

theorem minima_ok : (minima.all Envelope.allowed) = true := by decide +kernel

theorem upward_limits_ok : (upwardLimits.all Envelope.allowed) = true := by decide +kernel

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Only the validity of the flow records and their output inclusions remains. No section inequality is assumed separately. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Plans

structure Deliveries : Prop where
  minimum : ∀ C, Tree.includes C trough troughRoot → ∃ q : Travel,
    Program C .minimum q ∧ ∃ x ∈ minima, number x.beta ≤ C.lo.1 ∧ x.bounds q.P
  upward : ∀ C, Tree.includes C upward upwardRoot → ∃ q : Travel,
    Program C .up q ∧ ∃ x ∈ upwardLimits, number x.beta ≤ C.lo.1 ∧ x.bounds q.P
  transfers : ∀ j ∈ jobs, ∀ C ∈ j.plan.boxes j.root, ∃ (q : Travel) (f : Bool),
    Program C (peakKind f) q ∧ (transferLimit j).bounds q.P
  below : ∀ r ∈ rows, ∀ C ∈ (below r).boxes (rootAt r (lowStrip r)),
    ∃ (q : Travel) (f : Bool), Program C (peakKind f) q ∧ (belowLimit r).bounds q.P
  above : ∀ r ∈ rows, ∀ C ∈ (above r).boxes (rootAt r (highStrip r)),
    ∃ (q : Travel) (f : Bool), Program C (peakKind f) q ∧ (aboveLimit r).bounds q.P

theorem Deliveries.returns (d : Deliveries) : Returns where
  minimum := by
    intro C hc
    obtain ⟨q,t,x,v,p,h⟩ := d.minimum C hc
    exact ⟨q,t,Envelope.enter h (List.all_eq_true.mp minima_ok _ v) p⟩
  upward := by
    intro C hc
    obtain ⟨q,t,x,v,p,h⟩ := d.upward C hc
    exact ⟨q,t,Envelope.enter h (List.all_eq_true.mp upward_limits_ok _ v) p⟩
  transfers := by
    intro j hj C hc
    obtain ⟨q,f,v,a⟩ := d.transfers j hj C hc
    have e := Envelope.fits_of_enclosure a (List.all_eq_true.mp transfer_ok _ hj)
    rw [num_top] at e
    exact ⟨q,f,v,e⟩
  below := by
    intro r hr h C hc
    obtain ⟨q,f,t,a⟩ := d.below r hr C hc
    have p := List.all_eq_true.mp progress_ok _ hr
    exact ⟨q,f,t,Envelope.increasing a h ((Bool.and_eq_true _ _).mp p).1⟩
  above := by
    intro r hr h C hc
    obtain ⟨q,f,t,a⟩ := d.above r hr C hc
    have p := List.all_eq_true.mp progress_ok _ hr
    exact ⟨q,f,t,Envelope.decreasing a h ((Bool.and_eq_true _ _).mp p).2⟩

structure Integration (t : Collection) : Prop where
  outer : Deliveries
  core : ∀ d ∈ t, ∀ x ∈ d.2, Nonempty (Flight x)

theorem Integration.steps {t : Collection} (d : Integration t) : Steps t :=
  ⟨d.outer.returns,d.core⟩

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_integration (d : Integration Data.exports) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_steps d.steps
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.wide_of_integration
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Envelope.span_hold
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Envelope.fits_of_enclosure
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Envelope.increasing
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Envelope.decreasing
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Envelope.enter
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.progress_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.transfer_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.minima_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.upward_limits_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Deliveries.returns
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Integration.steps
```

### File `results/AASProgram.lean`

```lean
/-
Dyadic data for the return calculation.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The integer predicates in this module imply the inequalities for the
event, the analytic continuation and the two time checks. Initial
conditions and parameters are bounded on all four coordinate charts.
-/
import AASExtrema

set_option format.width 180

/-! The physical form of the Jacobian on the full complex parameter polydisc. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section

theorem complex_sum {b : ℂ} (hb : cDen b ≠ 0) :
    cP b + (kk:ℂ)*cQ b + cQ b + (mm:ℂ)*cV b = 1 := by
  have g : (gg:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr gg_pos.ne'
  unfold cP cQ cV
  field_simp
  unfold cDen
  ring

theorem complex_balance (b : ℂ) :
    (gg:ℂ)*cP b*cV b = (dd+cQ b)*cQ b := by
  have g : (gg:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr gg_pos.ne'
  rw [cP,mul_inv_cancel_left₀ g,cQ]
  ring

theorem complex_gain (k : Kind) {z : CVec} (p : cDen (z 0) ≠ 0) :
    let c := k.chart z
    c.gain = 1-(c.p+c.k*c.q+c.q+c.m*c.v) := by
  cases k <;> simp only [Kind.chart,flatChart,centerChart,complex_sum p,mul_zero,
    add_zero,sub_zero,sub_self]

theorem complex_jac (k : Kind) {z : CVec} (p : cDen (z 0) ≠ 0) (x : CVec) :
    let c := k.chart z
    c.jac x = c.physicalJac (c.physical x) :=
  Chart.jac_physical _ x (complex_gain k p)

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Polynomial clocks. Symmetry and regularity follow from the coefficient type. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

open Grid (Expression)
noncomputable section

def nominal (t : Terms) (z : CVec) := Grid.eval t (Grid.weights z)

theorem power_expr {f : CVec → ℂ} (h : algebraic f) (n : ℕ) :
    algebraic (fun z => f z ^ n) := by
  induction n with
  | zero => simp only [pow_zero]; exact Cone
  | succ n ih =>
    simp only [pow_succ]
    exact Expression.mul ih h

theorem scalar_expr (i : Index) (t : Terms) :
    algebraic (fun z => (value (t i):ℂ)*Grid.weights z i) := by
  have item (j : Fin 4) (n : ℕ) : algebraic (fun z => z j ^ n) :=
    power_expr (f:=fun z => z j) (.coord j) n
  exact Expression.mul (.const (value (t i)))
    (.mul (.mul (.mul (item 0 _) (item 1 _)) (item 2 _)) (item 3 _))

theorem nominal_expr (t : Terms) : algebraic (nominal t) := by
  have reg (S : Finset Index) :
      algebraic (fun z => ∑ i ∈ S, (value (t i):ℂ)*Grid.weights z i) := by
    induction S using Finset.induction_on with
    | empty => simp only [Finset.sum_empty]; exact Czero
    | @insert i S hi ih =>
      simp only [Finset.sum_insert hi]
      exact Expression.add (scalar_expr i t) ih
  exact reg Finset.univ

theorem nominal_real (t : Terms) (C : Cell) (v : Input) (big : Bool) :
    nominal t (encodeAt big C v) = ((nominal t (encodeAt big C v)).re:ℂ) := by
  have p := Expression.real (nominal_expr t) (x:=encodeAt big C v)
    (by intro i; simp [encodeAt])
  exact (Complex.conj_eq_iff_re.mp p).symm

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The running sum of chosen polynomial times suffices to validate the real clock, including signed final increments. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

noncomputable section

def clear (t : Terms) := (Grid.Model.mk t 0).enclosure.r < t 0

inductive Ticks : List Terms → Terms → Prop where
  | start : Ticks [] 0
  | next {ts : List Terms} {p q : Terms} :
      Ticks ts p → clear (p+q) → Ticks (q::ts) (p+q)

theorem nonnegative_stamp {p : Terms} {z : CVec} (hp : clear p) (hz : z ∈ polydisc) :
    0 ≤ (nominal p z).re := by
  let T : Grid.Model := ⟨p,0⟩
  have cmp : value T.enclosure.r < value T.enclosure.c :=
    div_lt_div_of_pos_right (by exact_mod_cast hp : (T.enclosure.r:ℝ) < (T.enclosure.c:ℝ)) Grid.scale_real
  have v := clockBound hz T
  rw [show T.r = 0 from rfl,sub_zero] at v
  change 0 ≤ clockValue T z
  linarith only [cmp,(abs_le.mp v).1]

theorem Ticks.valid {ts : List Terms} {p : Terms} (h : Ticks ts p) {C : Cell}
    (hw : ∀ i, 0 < enlargedWidth C.lo C.hi i) {v : Input} (hv : v ∈ Icc C.lo C.hi)
    (big : Bool) : let z := encodeAt big C v; Stamps z (ts.map nominal) (nominal p z).re := by
  let z := encodeAt big C v
  change Stamps z (ts.map nominal) (nominal p z).re
  induction h with
  | start =>
    have zero : nominal 0 z = 0 := by simp [nominal,Grid.eval]
    simp only [zero,Complex.zero_re,List.map_nil]
    exact .start
  | @next ts p q _ pos ih =>
    have eq : (nominal (p+q) z).re = (nominal p z).re + (nominal q z).re := by
      rw [nominal,Grid.eval_add,Complex.add_re]
      rfl
    rw [eq,List.map_cons]
    exact .next ih (nominal_real q C v big) (eq ▸ nonnegative_stamp pos (in_disc hw big hv))

end

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Arithmetic for four discs and the derivative matrix. A radius bounds all complex values, including at the boundary. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le)
abbrev Four (α : Type) := Fin 4 → α
abbrev DVec := Four Disc
abbrev DMat := Four DVec
abbrev ZVec := Four ℤ
abbrev ZMat := Four ZVec
def zeroD : Disc := ⟨0,0⟩
def oneD : Disc := ⟨Grid.scale,0⟩
def twoD : Disc := ⟨2*Grid.scale,0⟩

noncomputable section
def realV (w : ZVec) : Vec := fun i => value (w i)
def realM (w : ZMat) : Mat4 := fun i j => value (w i j)
def carries (a : DVec) (x : CVec) := ∀ i, (a i).Holds (x i)
def covers (A : DMat) (y : CMat) := ∀ i j, (A i j).Holds (y i j)
end

theorem zero : zeroD.Holds 0 := by simp [zeroD,Disc.Holds,Disc.center]
theorem one : oneD.Holds 1 := by simp [oneD,Disc.Holds,Disc.center]
theorem two : twoD.Holds 2 := by
  simp [twoD,two_mul,Disc.Holds,Disc.center]
  norm_num

def pad (a : Disc) (r w : ℤ) : Disc := ⟨a.c,a.r+up r w⟩
def widen (a : DVec) (r : ℤ) (w : ZVec) : DVec := fun i => pad (a i) r (w i)
def dotD (A : DMat) (v : DVec) (i : Fin 4) : Disc :=
  let p := fun j => (A i j).mul (v j)
  (((p 0).add (p 1)).add (p 2)).add (p 3)

variable {a : DVec} {A : DMat} {x y : CVec} {B : CMat} {w : ZVec} {r : ℤ}

theorem wider (h : carries a x) (v : ∀ i, ‖y i-x i‖ ≤ value r*realV w i) :
    carries (widen a r w) y := by
  intro i
  apply (Grid.triangle _ (x i) _).trans
  change _ ≤ value ((a i).r+up r (w i))
  rw [value_add,add_comm (value (a i).r)]
  exact add_le_add ((v i).trans (up_bound _ _).1) (h i)

theorem dot_valid (m : covers A B) (v : carries a x) : carries (dotD A a) (applyC B x) := by
  intro i
  have t (j) := (m i j).times (v j)
  simp [applyC,Fin.sum_univ_succ,←add_assoc]
  exact (((t 0).plus (t 1)).plus (t 2)).plus (t 3)

theorem real_cap {q : Disc} {z : ℂ} (h : q.Holds z) : z.re ≤ value (q.c+q.r) := by
  have g := (Complex.abs_re_le_norm _).trans h
  simp only [Disc.center,Complex.sub_re,Complex.ofReal_re] at g
  rw [value_add]
  linarith only [(abs_le.mp g).2]

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The complex Jacobian discs at order zero. The same dot product applies in the event tube and in the linear transport calculation. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure Parameters where
  d : Disc
  e : Disc
  f : Disc
  g : Disc
  k : Disc
  m : Disc
  base : DVec
  scale : Disc

namespace Parameters

def form (a : Parameters) (x : DVec) : Disc :=
  (((x 0).add (a.k.mul (x 1))).add (x 2)).add (a.m.mul (x 3))

def physical (a : Parameters) (x : DVec) : DVec := fun i =>
  (a.scale.mul (x i)).add (a.base i)

def jacobian (a : Parameters) (x : DVec) : DMat :=
  ![![((oneD.add (a.form x).neg).add (x 0).neg),a.k.neg.mul (x 0),(x 0).neg,a.m.neg.mul (x 0)],
    ![a.g.mul (x 3),a.d.neg.add (x 2).neg,(x 1).neg,a.g.mul (x 0)],
    ![zeroD,a.e,a.e.neg,zeroD],![zeroD,a.f,zeroD,a.f.neg]]

def jac (a : Parameters) (x : DVec) := a.jacobian (a.physical x)

structure Valid (a : Parameters) (c : Comparison.Chart) : Prop where
  d : a.d.Holds c.d
  e : a.e.Holds c.e
  f : a.f.Holds c.f
  g : a.g.Holds c.g
  k : a.k.Holds c.k
  m : a.m.Holds c.m
  base : carries a.base ![c.p,c.q,c.q,c.v]
  scale : a.scale.Holds c.scale
  gain : c.gain = 1-(c.p+c.k*c.q+c.q+c.m*c.v)

variable {a : Parameters} {c : Comparison.Chart} {x : DVec} {u : CVec} (p : a.Valid c)
include p

theorem Valid.form (v : carries x u) : (a.form x).Holds (c.form u) :=
  (((v 0).plus (p.k.times (v 1))).plus (v 2)).plus (p.m.times (v 3))

theorem Valid.physical (v : carries x u) : carries (a.physical x) (c.physical u) := by
  intro i
  have t := (p.base i).plus (p.scale.times (v i))
  have eq : a.physical x i = (a.base i).add (a.scale.mul (x i)) := by
    simp [Parameters.physical,Disc.add,add_comm]
  rw [eq]
  fin_cases i <;> exact t

theorem Valid.jacobian (v : carries x u) :
    covers (a.jacobian x) (c.physicalJac u) := by
  intro i j
  fin_cases i <;> fin_cases j
  · rw [Chart.physicalJac]
    simp only [sub_eq_add_neg]
    exact (one.plus (p.form v).minus).plus (v 0).minus
  · exact p.k.minus.times (v 0)
  · exact (v 0).minus
  · exact p.m.minus.times (v 0)
  · exact p.g.times (v 3)
  · rw [Chart.physicalJac]
    simp only [sub_eq_add_neg]
    exact p.d.minus.plus (v 2).minus
  · exact (v 1).minus
  · exact p.g.times (v 0)
  · exact zero
  · exact p.e
  · exact p.e.minus
  · exact zero
  · exact zero
  · exact p.f
  · exact zero
  · exact p.f.minus

theorem Valid.jac (v : carries x u) : covers (a.jac x) (c.jac u) := by
  rw [Chart.jac_physical _ _ p.gain]
  exact p.jacobian (p.physical v)

end Parameters

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! An integer matrix acting on four velocity caps, and a disc for the third derivative of Y. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def costs (A : DMat) (w : ZVec) : ZVec :=
  fun i => ∑ j, up (A i j).cap (w j)

def drift (p : Parameters) (A : DMat) (v : DVec) : Disc :=
  let q := ((p.g.mul (v 0)).mul (v 3)).add ((v 1).mul (v 2)).neg
  let z := (twoD.mul p.scale).mul q
  z.add (dotD A (dotD A v) 1)

variable {a : Parameters} {c : Comparison.Chart} {A : DMat} {B : CMat}
  {v : DVec} {u x : CVec} {w : ZVec}

theorem action_cap (mj : covers A B) (vx : ∀ i, ‖x i‖ ≤ realV w i) (i : Fin 4) :
    ‖applyC B x i‖ ≤ realV (costs A w) i := by
  rw [applyC,realV,costs,Grid.value_sum]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  rw [norm_mul]
  exact (mul_le_mul (mj i j).upper (vx j) (norm_nonneg _)
    ((norm_nonneg _).trans (mj i j).upper)).trans (up_bound _ _).1

theorem costs_pos (mj : covers A B) (p : ∀ i, 0 ≤ realV w i) (i : Fin 4) :
    0 ≤ realV (costs A w) i :=
  (norm_nonneg _).trans (action_cap (x:=0) mj (by simpa using p) i)

theorem drift_ok (p : a.Valid c) (mj : covers A (c.jac x)) (h : carries v (c.field x)) :
    (drift a A v).Holds (c.jerk x 1) := by
  have b : (((a.g.mul (v 0)).mul (v 3)).add ((v 1).mul (v 2)).neg).Holds
      (c.bil (c.field x) (c.field x) 1) := by
    rw [Chart.bil]
    simp only [sub_eq_add_neg]
    exact ((p.g.times (h 0)).times (h 3)).plus ((h 1).times (h 2)).minus
  exact ((two.times p.scale).times b).plus (dot_valid mj (dot_valid mj h) 1)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The successful strict velocity test yields the entire TimeTube proposition on each exact initial state. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def around (a : Parameters) (X : DVec) (r : ℤ) (w : ZVec) : DMat :=
  a.jac (widen X r w)

def accBound (a : Parameters) (X : DVec) (r : ℤ) (w : ZVec) :=
  costs (around a X r w) w

def jerkBound (a : Parameters) (X V : DVec) (r : ℤ) (w : ZVec) :=
  (drift a (around a X r w) (widen V r (accBound a X r w))).cap

def tubeTest (a : Parameters) (X V : DVec) (r : ℤ) (w : ZVec) :=
  decide (0 < r ∧ ∀ i, 0 ≤ w i ∧ (V i).cap+up r (accBound a X r w i) < w i)

variable {a : Parameters} {c : Comparison.Chart} {X V : DVec} {u : CVec}
  {w : ZVec} {r : ℤ}

theorem tube_ok (p : a.Valid c) (x0 : carries X u) (dx : carries V (c.field u))
    (h : tubeTest a X V r w = true) :
    TimeTube c u (value r) (value (jerkBound a X V r w)) (realV w)
      (realV (accBound a X r w)) := by
  simp only [tubeTest,decide_eq_true_eq] at h
  have pos := value_pos.mpr h.1
  have nonneg (i) : 0 ≤ realV w i := value_nonneg.mpr (h.2 i).1
  have covers_at {x : CVec} (z : ∀ i, ‖x i-u i‖ ≤ value r*realV w i) :
      covers (around a X r w) (c.jac x) := p.jac (wider x0 z)
  have covers_start := covers_at (x:=u)
    (fun i => by simpa using mul_nonneg pos.le (nonneg i))
  refine ⟨pos,costs_pos covers_start nonneg,?_,?_,?_⟩
  · intro i
    have e := value_lt.mpr (h.2 i).2
    rw [value_add] at e
    exact (add_le_add (dx i).upper (up_bound _ _).1).trans_lt e
  · intro x z y i
    exact action_cap (covers_at z) y i
  · intro x z y
    exact (drift_ok p (covers_at z) (wider dx y)).upper

theorem jerk_pos (p : a.Valid c) (x0 : carries X u) (dx : carries V (c.field u))
    (h : tubeTest a X V r w = true) :
    0 ≤ value (jerkBound a X V r w) := by
  have q := tube_ok p x0 dx h
  have v (i) := mul_nonneg q.pos.le ((norm_nonneg _).trans (q.start i).le)
  have k (i) := mul_nonneg q.pos.le (q.cost i)
  exact (norm_nonneg _).trans (q.jerk u (fun i => by simpa using v i)
    (fun i => by simpa using k i))

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Stationary-point and slope tests in integer units. All bounds below use the proposed correction radius. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def steep (s : Disc) := -(s.c+s.r)

structure Amplitude where
  p : Parameters
  x : DVec
  v : DVec
  s : Disc
  w : ZVec

namespace Amplitude
variable (d : Amplitude)

def jerk (r : ℤ) := jerkBound d.p d.x d.v r d.w
def change (r : ℤ) := up r (d.jerk r)
def margin (r : ℤ) := steep d.s - d.change r
def cost (r : ℤ) := accBound d.p d.x r d.w

def correction (r : ℤ) :=
  tubeTest d.p d.x d.v r d.w &&
  decide (0 < steep d.s ∧ 0 ≤ d.jerk r ∧ 0 ≤ (d.v 1).cap ∧
    0 < d.margin r ∧ (d.v 1).cap < Grid.down (d.margin r) r)

def guard (r : ℤ) :=
  tubeTest d.p d.x d.v r d.w &&
  decide (Grid.scale ≤ 500*r ∧ r ≤ Grid.scale ∧
    0 ≤ d.jerk r ∧ d.s.c+d.s.r+d.change r < 0)

structure At (c : Comparison.Chart) (u : CVec) : Prop where
  eq : d.p.Valid c
  start : carries d.x u
  rhs : carries d.v (c.field u)
  slope : d.s.Holds (c.accel u 1)

variable {d} {c : Comparison.Chart} {u : CVec} {r : ℤ}

theorem correct (hc : d.correction r = true) :
    0 < value (steep d.s) ∧ 0 ≤ value (d.jerk r) ∧ 0 ≤ value (d.v 1).cap ∧
    value r * value (d.jerk r) < value (steep d.s) ∧
    value (d.v 1).cap < value r * (value (steep d.s)-value r*value (d.jerk r)) := by
  simp only [correction,Bool.and_eq_true,decide_eq_true_eq] at hc
  obtain ⟨test,pos,jerk,cap,s,b⟩ := hc
  simp only [tubeTest,decide_eq_true_eq] at test
  have p := value_pos.mpr test.1
  have q := (up_bound r (d.jerk r)).1
  have v := sub_le_sub_left q (value (steep d.s))
  rw [←Grid.value_sub] at v
  have v' : value (d.margin r) ≤ _ := v
  refine ⟨value_pos.mpr pos,value_nonneg.mpr jerk,value_nonneg.mpr cap,?_,?_⟩
  · exact sub_pos.mp ((value_pos.mpr s).trans_le v')
  · apply (value_lt.mpr b).trans_le
    exact (Grid.down_bound (d.margin r) r).1.trans
      ((mul_comm _ _).le.trans (mul_le_mul_of_nonneg_left v' p.le))

theorem At.cert (e : d.At c u) (hc : d.correction r = true) :
    TimeTube c u (value r) (value (d.jerk r)) (realV d.w) (realV (d.cost r)) ∧
    ‖c.field u 1‖ ≤ value (d.v 1).cap ∧ ((c.accel u 1).re ≤ -value (steep d.s)) := by
  have test := (Bool.and_eq_true _ _).mp hc
  refine ⟨tube_ok e.eq e.start e.rhs test.1,(e.rhs 1).upper,?_⟩
  rw [steep,Grid.value_neg,neg_neg]
  exact real_cap e.slope

theorem At.guard (e : d.At c u) (hc : d.guard r = true) :
    0.00199 ≤ value r ∧ value r ≤ 1 ∧ 0 ≤ value (d.jerk r) ∧
    TimeTube c u (value r) (value (d.jerk r)) (realV d.w) (realV (d.cost r)) ∧
    (c.accel u 1).re + value r * value (d.jerk r) < 0 := by
  simp only [Amplitude.guard,Bool.and_eq_true,decide_eq_true_eq] at hc
  obtain ⟨test,lo,hi,n,b⟩ := hc
  refine ⟨?_,(value_le.mpr hi).trans_eq Grid.value_scale,value_nonneg.mpr n,
    tube_ok e.eq e.start e.rhs test,?_⟩
  · have g : (Grid.scale:ℝ) ≤ 500*(r:ℝ) := by exact_mod_cast lo
    rw [Grid.value,le_div_iff₀ Grid.scale_real]
    linarith only [g,Grid.scale_real]
  · have z := value_lt.mpr b
    rw [value_add,Grid.value_zero] at z
    exact (add_le_add (real_cap e.slope) (up_bound _ _).1).trans_lt z

end Amplitude

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Integer operations with propagated validity flags. These definitions have no inputs of real or complex type. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

abbrev PM := Grid.Model
abbrev PMVec := Four PM

def shift (a : Terms) := (Grid.mass a).toNat.log2 - 61
def packable (a : Terms) := decide (shift a ≤ 39 ∧ Grid.mass a / 2^(shift a) < 2^62)

theorem shift_ok {a : Terms} (p : packable a = true) : Grid.fits a (shift a) :=
  by unfold Grid.fits; exact of_decide_eq_true p

def proposal (x : PM) : Terms :=
  let center : Disc := ⟨Grid.Disc.inverseCenter (x.a 0),0⟩
  let h : PM := ⟨fun i => if i = 0 then 0 else x.a i,0⟩
  let next := fun q : PM =>
    (Grid.Model.scalar center (Grid.one.sub (Grid.mul h q (shift h.a) (shift q.a)))).polynomial
  (next (next (next (next (Grid.Model.const center))))).a

structure Block where
  out : PM
  ok : Bool

namespace Block

def pure (p : PM) : Block := ⟨p,true⟩
def ofDisc (p : Disc) : Block := pure (Grid.Model.const p)
def terms (a : Terms) : Block := pure ⟨a,0⟩
def add (x y : Block) : Block := ⟨x.out.add y.out,x.ok && y.ok⟩
def sub (x y : Block) : Block := ⟨x.out.sub y.out,x.ok && y.ok⟩
def times (x y : Block) : Block :=
  ⟨Grid.mul x.out y.out (shift x.out.a) (shift y.out.a),
   x.ok && y.ok && packable x.out.a && packable y.out.a⟩
def scalar (r : Disc) (x : Block) : Block := ⟨Grid.Model.scalar r x.out,x.ok⟩
def divide (x : Block) (n : ℤ) : Block := ⟨x.out.divide n,x.ok && decide (0 < n)⟩
def separated (x : Block) := decide (x.out.enclosure.r < |x.out.enclosure.c|)
def inv (x : Block) : Block :=
  let p := proposal x.out
  ⟨Grid.invert x.out p (shift p) (shift x.out.a),
   x.ok && x.separated && packable p && packable x.out.a⟩
def div (x y : Block) := x.times y.inv

def Gives (u : Block) (z : CVec) (x : ℂ) := u.ok = true → Grid.Encloses u.out z x

variable {u v : Block} {x y : ℂ} {z : CVec} {p : Disc}

theorem disc (h : p.Holds x) : (ofDisc p).Gives z x :=
  fun _ => Grid.Model.const_holds h (Grid.base_weight _)

theorem polynomial (p : Terms) : (terms p).Gives z (nominal p z) :=
  fun _ => Grid.Model.polynomial_holds ⟨p,0⟩ (Grid.weights z)

theorem Gives.add (h : u.Gives z x) (g : v.Gives z y) : (u.add v).Gives z (x+y) := by
  intro t
  obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp t
  exact Grid.Model.Holds.plus (h a) (g b)

theorem Gives.sub (h : u.Gives z x) (g : v.Gives z y) : (u.sub v).Gives z (x-y) := by
  intro t
  obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp t
  exact Grid.Model.Holds.minus (h a) (g b)

theorem Gives.times (h : u.Gives z x) (g : v.Gives z y) (hz : z ∈ polydisc) :
    (u.times v).Gives z (x*y) := by
  intro t
  simp only [Block.times,Bool.and_eq_true] at t
  exact Grid.checked_product hz (h t.1.1.1) (g t.1.1.2) (shift_ok t.1.2) (shift_ok t.2)

theorem Gives.scalar (h : u.Gives z x) (g : p.Holds y) (hz : z ∈ polydisc) :
    (Block.scalar p u).Gives z (y*x) :=
  fun t => Grid.Model.Holds.scalar (h t) g (Grid.basis_unit hz)

theorem Gives.divide (h : u.Gives z x) (n : ℤ) (hz : z ∈ polydisc) :
    (u.divide n).Gives z (x/(n:ℂ)) := by
  intro t
  simp only [Block.divide,Bool.and_eq_true,decide_eq_true_eq] at t
  exact Grid.Model.Holds.divide (h t.1) (Grid.basis_unit hz) t.2

theorem Gives.sep (h : u.Gives z x) (hz : z ∈ polydisc)
    (ok : u.ok = true) (check : u.separated = true) : x ≠ 0 :=
  (Grid.Model.Holds.disc (h ok) (Grid.basis_unit hz) (Grid.base_weight _)).sep
    (of_decide_eq_true check)

theorem Gives.inv (h : u.Gives z x) (hz : z ∈ polydisc) : u.inv.Gives z x⁻¹ := by
  intro t
  simp only [Block.inv,Bool.and_eq_true] at t
  exact (Grid.checked_inverse hz (h t.1.1.1) (of_decide_eq_true t.1.1.2) (proposal u.out)
    (shift_ok t.1.2) (shift_ok t.2)).2

theorem Gives.div (h : u.Gives z x) (g : v.Gives z y) (hz : z ∈ polydisc) :
    (u.div v).Gives z (x/y) := by
  rw [div_eq_mul_inv]
  exact h.times (g.inv hz) hz

end Block

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The program constants and the equilibrium quantities on an entire complex parameter disc. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def dD := Disc.rational 322581 100000
def eD := Disc.rational 112903 100000
def fD := Disc.rational 741935 100000
def kD := eD.mul (Disc.rational 135796 10).reciprocal
def gD := ((Disc.rational 301451 10000).mul dD).mul fD.reciprocal
def mD := kD.mul gD

theorem dD_valid : dD.Holds dd := by
  simpa [dd,dD] using Disc.rational_correct 322581 (d:=100000) (by decide)
theorem eD_valid : eD.Holds ee := by
  simpa [ee,eD] using Disc.rational_correct 112903 (d:=100000) (by decide)
theorem fD_valid : fD.Holds ff := by
  simpa [ff,fD] using Disc.rational_correct 741935 (d:=100000) (by decide)
theorem kD_valid : kD.Holds kk := by
  simpa [kk,kD] using eD_valid.div
    (Disc.rational_correct 135796 (d:=10) (by decide)) (by decide +kernel)
theorem gD_valid : gD.Holds gg := by
  simpa [gg,gD] using
    ((Disc.rational_correct 301451 (d:=10000) (by decide)).times dD_valid).div
      fD_valid (by decide +kernel)
theorem mD_valid : mD.Holds mm := by
  simpa only [mm,mD,Complex.ofReal_mul] using kD_valid.times gD_valid
theorem g_inv : gD.reciprocal.Holds (gg:ℂ)⁻¹ :=
  gD_valid.inv (by decide +kernel)

def denom (b : Block) : Block :=
  ((Block.ofDisc (gD.mul mD)).add (Block.scalar (gD.mul (oneD.add kD)) b)).add (b.times b)
def eqV (b : Block) : Block :=
  ((Block.ofDisc gD).sub (Block.scalar dD b)).div (denom b)
def eqQ (b : Block) := b.times (eqV b)
def eqH (b : Block) := ((Block.ofDisc oneD).sub b).times (eqV b)
def eqP (b : Block) :=
  Block.scalar gD.reciprocal (b.times ((Block.ofDisc dD).add (eqQ b)))
def eqA (b r : Block) :=
  ((eqQ b).sub (Block.ofDisc (Disc.rational 9 100))).times r

variable {b r : Block} {z : CVec} {x y : ℂ} (hz : z ∈ polydisc) (hb : b.Gives z x)
include hz hb

theorem denominator_valid : (denom b).Gives z (cDen x) :=
  ((Block.disc (gD_valid.times mD_valid)).add
    (hb.scalar (gD_valid.times (one.plus kD_valid)) hz)).add (hb.times hb hz)

theorem v_valid : (eqV b).Gives z (cV x) :=
  ((Block.disc gD_valid).sub (hb.scalar dD_valid hz)).div (denominator_valid hz hb) hz

theorem q_valid : (eqQ b).Gives z (cQ x) := hb.times (v_valid hz hb) hz

theorem h_valid : (eqH b).Gives z (cH x) :=
  ((Block.disc one).sub hb).times (v_valid hz hb) hz

theorem p_valid : (eqP b).Gives z (cP x) :=
  (hb.times ((Block.disc dD_valid).add (q_valid hz hb)) hz).scalar g_inv hz

theorem a_valid (hr : r.Gives z y) : (eqA b r).Gives z (cA x y) := by
  have t : (Disc.rational 9 100).Holds (9/100) := by
    simpa using Disc.rational_correct 9 (d:=100) (by decide)
  exact ((q_valid hz hb).sub (Block.disc t)).times hr hz

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The rational profile in the section chart, including the final multiplication by a zero coefficient in the Horner loop. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def profileX (b : Block) :=
  ((Block.scalar (Disc.rational 100 1) b).sub (Block.ofDisc (Disc.rational 88 1))).divide 12
def profileY (a : Block) :=
  (Block.scalar twoD a).div (a.add (Block.ofDisc twoD))

def quad (x : Block) (i j k : ℤ) :=
  (Block.ofDisc (Disc.rational i 100000000)).add
    (x.times ((Block.ofDisc (Disc.rational j 100000000)).add
      (Block.scalar (Disc.rational k 100000000) x)))

def applyRow (x y r : Block) (i j k : ℤ) :=
  (quad x i j k).add (y.times r)

def profileS (b a : Block) :=
  let step := applyRow (profileX b) (profileY a)
  let r := step (Block.ofDisc zeroD) 1424701 (-770773) 1298672
  let r := step r 585474 (-1674239) (-1518183)
  let r := step r 9369718 5341731 707284
  step r 52501590 (-6169842) 130873

def profileT (b a : Block) :=
  let step := applyRow (profileX b) (profileY a)
  let r := step (Block.ofDisc zeroD) (-75482) 56548 (-122642)
  let r := step r (-125335) 79261 128666
  let r := step r (-338050) (-290407) 976
  step r 3001448 292770 (-45058)

variable {a b x y r : Block} {z : CVec} {u v t : ℂ} (hz : z ∈ polydisc)
include hz

theorem profileX_valid (hb : b.Gives z u) : (profileX b).Gives z ((100*u-88)/12) := by
  have p := ((hb.scalar (Disc.rational_correct 100 (d:=1) (by decide)) hz).sub
    (Block.disc (Disc.rational_correct 88 (d:=1) (by decide)))).divide 12 hz
  simpa [profileX] using p

theorem profileY_valid (ha : a.Gives z v) : (profileY a).Gives z (2*v/(v+2)) :=
  (ha.scalar two hz).div (ha.add (Block.disc two)) hz

theorem quad_valid (h : x.Gives z u) (i j k : ℤ) :
    (quad x i j k).Gives z (cquad u i j k/100000000) := by
  have t (n : ℤ) := Disc.rational_correct n (d:=100000000) (by decide)
  have w := (Block.disc (t i)).add (h.times ((Block.disc (t j)).add
    (h.scalar (t k) hz)) hz)
  have eq : cquad u i j k / 100000000 =
      (i:ℂ)/100000000 + u*((j:ℂ)/100000000 + (k:ℂ)/100000000*u) := by
    simp only [cquad,Complex.ofReal_intCast]
    ring
  rw [eq]
  simpa only [quad,Int.cast_ofNat] using w

theorem row_valid (h : x.Gives z u) (g : y.Gives z v) (p : r.Gives z (t/100000000))
    (i j k : ℤ) : (applyRow x y r i j k).Gives z ((cquad u i j k + v*t)/100000000) := by
  rw [add_div,mul_div_assoc]
  exact (quad_valid hz h i j k).add (g.times p hz)

theorem profile_valid (hb : b.Gives z u) (ha : a.Gives z v) :
    (profileS b a).Gives z (cS u v) ∧ (profileT b a).Gives z (cT u v) := by
  have first : (Block.ofDisc zeroD).Gives z ((0:ℂ)/100000000) := by
    rw [zero_div]
    exact Block.disc zero
  have row {q : Block} {t : ℂ} (e : q.Gives z (t/100000000)) :=
    row_valid hz (profileX_valid hz hb) (profileY_valid hz ha) e
  constructor
  · have s := row first 1424701 (-770773) 1298672
    have r := row s 585474 (-1674239) (-1518183)
    have w := row r 9369718 5341731 707284
    simpa only [profileS,cS,mul_zero,add_zero,Int.cast_ofNat,Int.cast_neg] using
      row w 52501590 (-6169842) 130873
  · have s := row first (-75482) 56548 (-122642)
    have r := row s (-125335) 79261 128666
    have w := row r (-338050) (-290407) 976
    simpa only [profileT,cT,mul_zero,add_zero,Int.cast_ofNat,Int.cast_neg] using
      row w 3001448 292770 (-45058)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Single-axis coefficients and the affine normalization of a closed input cell. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def axis (i : Fin 4) : Index := ⟨i.val+1,by omega⟩
def axisModel (d : Disc) (i : Fin 4) : PM :=
  ⟨fun j => if j = axis i then d.c else 0,d.r⟩

theorem axis_weight (z : CVec) (i : Fin 4) : Grid.weights z (axis i) = z i := by
  fin_cases i
  · change Grid.monomial z (1,0,0,0) = z 0; simp [Grid.monomial]
  · change Grid.monomial z (0,1,0,0) = z 1; simp [Grid.monomial]
  · change Grid.monomial z (0,0,1,0) = z 2; simp [Grid.monomial]
  · change Grid.monomial z (0,0,0,1) = z 3; simp [Grid.monomial]

theorem axis_value (z : CVec) (d : Disc) (i : Fin 4) :
    nominal (axisModel d i).a z = d.center*z i := by
  rw [nominal,Grid.eval,Finset.sum_eq_single (axis i)]
  · simp [axisModel,axis_weight,Disc.center]
  · intro j _ n
    simp [axisModel,n]
  · simp

theorem axis_holds {d : Disc} {z : CVec} {u : ℂ} (h : d.Holds u) (hz : z ∈ polydisc)
    (i : Fin 4) : Grid.Encloses (axisModel d i) z (u*z i) := by
  change ‖u*z i-nominal (axisModel d i).a z‖ ≤ value d.r
  rw [axis_value,←sub_mul,norm_mul]
  exact (mul_le_of_le_one_right (norm_nonneg _) (hz i)).trans h

def centerD (C : Cell) (i : Fin 4) :=
  Disc.rational ((interval C i).l+(interval C i).h) (2*baseS)

def widthD (big : Bool) (C : Cell) (i : Fin 4) :=
  if big = true ∧ i ≠ 0 then
    Disc.rational (3*((interval C i).h-(interval C i).l)) (4*baseS)
  else Disc.rational ((interval C i).h-(interval C i).l) (2*baseS)

def inputs (big : Bool) (C : Cell) (i : Fin 4) : Block :=
  (Block.ofDisc (centerD C i)).add (Block.pure (axisModel (widthD big C i) i))

theorem endpoints (C : Cell) (i : Fin 4) :
    coords C.lo i = (interval C i).l/(baseS:ℝ) ∧ coords C.hi i = (interval C i).h/(baseS:ℝ) := by
  fin_cases i <;> exact ⟨rfl,rfl⟩

theorem centerD_holds (C : Cell) (i : Fin 4) : (centerD C i).Holds (origin C i) := by
  rw [origin,(endpoints C i).1,(endpoints C i).2]
  unfold centerD
  convert Disc.rational_correct _ (d:=2*baseS) (by decide) using 1
  push_cast
  ring

theorem widthD_holds (big : Bool) (C : Cell) (i : Fin 4) :
    (widthD big C i).Holds (width big C i) := by
  have sm : (Disc.rational ((interval C i).h-(interval C i).l) (2*baseS)).Holds
      (((coords C.hi i-coords C.lo i)/2:ℝ):ℂ) := by
    rw [(endpoints C i).1,(endpoints C i).2]
    convert Disc.rational_correct _ (d:=2*baseS) (by decide) using 1
    push_cast
    ring
  have lg : (Disc.rational (3*((interval C i).h-(interval C i).l)) (4*baseS)).Holds
      ((3*(coords C.hi i-coords C.lo i)/4:ℝ):ℂ) := by
    rw [(endpoints C i).1,(endpoints C i).2]
    convert Disc.rational_correct _ (d:=4*baseS) (by decide) using 1
    push_cast
    ring
  by_cases h : i = 0 <;> cases big <;>
    simp [width,enlargedWidth,widthD,h] at sm lg ⊢ <;> first | exact sm | exact lg

theorem inputs_valid {z : CVec} (hz : z ∈ polydisc) (big : Bool) (C : Cell) (i : Fin 4) :
    (inputs big C i).Gives z (decode big C z i) :=
  (Block.disc (centerD_holds C i)).add (g:=fun _ => axis_holds (widthD_holds big C i) hz i)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Starting states from integer blocks in the peak and minimum charts. Scaling cancels the small amplitude before divisions. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

abbrev BVec := Four Block

def uni := Block.ofDisc oneD
def nilB := Block.ofDisc zeroD
def fieldD := Block.ofDisc dD
def weight_d (b : Block) := fieldD.add (eqQ b)
def zBranch (b a s : Block) := uni.sub (s.add (profileS b a))
def wBranch (b a t : Block) :=
  uni.sub ((t.add (profileT b a)).times ((eqV b).add a))
def yBranch (b a : Block) := (eqQ b).add a
def denBranch (b a w : Block) := Block.scalar gD ((eqV b).add (a.times w))

def peakInput (f : Bool) (b a s t : Block) : BVec :=
  let Z := zBranch b a s
  let W := wBranch b a t
  let Y := yBranch b a
  let d := denBranch b a W
  if f then
    let u := (((weight_d b).add (Y.times Z)).sub (Block.scalar gD ((eqP b).times W))).div d
    ![u,uni,Z,W]
  else
    let A := (eqQ b).add (a.times Z)
    let B := (eqV b).add (a.times W)
    ![(((fieldD.add A).times Y).div d),Y,A,B]

def bottomInput (b r s t : Block) : BVec :=
  let a := eqA b r
  let l := (eqV b).sub a
  let z := s.sub uni
  let w := (t.times l).sub uni
  let x := (uni.sub ((eqH b).div l)).times z
  let y := ((uni.sub b).times (weight_d b)).div l
  let g := Block.scalar gD ((eqP b).times t)
  let d := Block.scalar gD (uni.add (a.times t))
  ![((x.sub y).sub g).div d,Block.ofDisc oneD.neg,z,w]

def eighth := Block.ofDisc (Disc.rational 1 8)
def crossingInput (b r s t : Block) : BVec :=
  ![r,eighth,s,(eighth.add (eqH b)).times t]

def agrees (X : BVec) (z : CVec) (x : CVec) := ∀ i, (X i).Gives z (x i)

variable {a b s t : Block} {z : CVec} {u v j k : ℂ} (hz : z ∈ polydisc)
  (hb : b.Gives z u) (ha : a.Gives z v) (hs : s.Gives z j) (ht : t.Gives z k)

theorem uni_valid (z : CVec) : uni.Gives z 1 := Block.disc one
theorem nilB_valid (z : CVec) : nilB.Gives z 0 := Block.disc zero
theorem fieldD_valid (z : CVec) : fieldD.Gives z dd := Block.disc dD_valid

include hz hb ha ht

theorem w_valid : (wBranch b a t).Gives z (1-(cT u v+k)*(cV u+v)) := by
  have g : (t.add (profileT b a)).Gives z (cT u v+k) :=
    add_comm k (cT u v) ▸ ht.add (profile_valid hz hb ha).2
  exact (uni_valid z).sub (g.times ((v_valid hz hb).add ha) hz)

theorem den_valid : (denBranch b a (wBranch b a t)).Gives z ((gg:ℂ)*startW u v k) :=
  ((v_valid hz hb).add (ha.times (w_valid hz hb ha ht) hz)).scalar gD_valid hz

include hs

theorem peak_valid (f : Bool) : agrees (peakInput f b a s t) z (cPeak f u v j k) := by
  have g : (s.add (profileS b a)).Gives z (cS u v+j) :=
    add_comm j (cS u v) ▸ hs.add (profile_valid hz hb ha).1
  have y := (q_valid hz hb).add ha
  have z0 := (uni_valid z).sub g
  have w := w_valid hz hb ha ht
  have d := den_valid hz hb ha ht
  intro i
  cases f <;> fin_cases i
  · exact (((fieldD_valid z).add ((q_valid hz hb).add (ha.times z0 hz))).times y hz).div d hz
  · exact y
  · exact (q_valid hz hb).add (ha.times z0 hz)
  · exact (v_valid hz hb).add (ha.times w hz)
  · exact ((((fieldD_valid z).add (q_valid hz hb)).add (y.times z0 hz)).sub
      (((p_valid hz hb).times w hz).scalar gD_valid hz)).div d hz
  · exact uni_valid z
  · exact z0
  · exact w

theorem bottom_valid : agrees (bottomInput b a s t) z (cMinimum u v j k) := by
  have y := a_valid hz hb ha
  have l := (v_valid hz hb).sub y
  have v0 := hs.sub (uni_valid z)
  have f := (uni_valid z).sub ((h_valid hz hb).div l hz)
  have g := (((uni_valid z).sub hb).times ((fieldD_valid z).add (q_valid hz hb)) hz).div l hz
  have m := ((p_valid hz hb).times ht hz).scalar gD_valid hz
  have d := ((uni_valid z).add (y.times ht hz)).scalar gD_valid hz
  intro i
  fin_cases i
  · exact (((f.times v0 hz).sub g).sub m).div d hz
  · exact Block.disc one.minus
  · exact v0
  · exact (ht.times l hz).sub (uni_valid z)

theorem crossing_valid : agrees (crossingInput b a s t) z (cUp u v j k) := by
  have e : eighth.Gives z (1/8) := by
    apply Block.disc
    simpa using Disc.rational_correct 1 (d:=8) (by decide)
  intro i
  fin_cases i
  · exact ha
  · exact e
  · exact hs
  · exact (e.add (h_valid hz hb)).times ht hz

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! All chart starts on actual affine inputs. An endpoint rectangle uses the four component model errors. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def startBlocks (k : Kind) (z : BVec) : BVec :=
  match k with
  | .plain => peakInput false (z 0) (z 1) (z 2) (z 3)
  | .scaled => peakInput true (z 0) (z 1) (z 2) (z 3)
  | .minimum => bottomInput (z 0) (z 1) (z 2) (z 3)
  | .up => crossingInput (z 0) (z 1) (z 2) (z 3)

def raw (x : BVec) : PMVec := fun i => (x i).out
def allOK (x : BVec) := decide (∀ i, (x i).ok = true)
def boxAt (p : PMVec) (z : CVec) : Set CVec := {x | ∀ i, Grid.Encloses (p i) z (x i)}
def bounds (x : PMVec) : DVec := fun i => (x i).enclosure
def liftPM (x : PMVec) : BVec := fun i => Block.pure (x i)
def bump (X : PMVec) (r : ℤ) (w : ZVec) : PMVec :=
  fun i => ⟨(X i).a,(X i).r+up r (w i)⟩

variable {z x y : CVec} {X : PMVec} {D : BVec} {r : ℤ} {w : ZVec}

theorem agrees.toBox (a : agrees D z x) (t : allOK D = true) : x ∈ boxAt (raw D) z := by
  simp only [allOK,decide_eq_true_eq] at t
  exact fun i => (a i) (t i)

theorem lift_valid (h : x ∈ boxAt X z) : agrees (liftPM X) z x :=
  fun i _ => h i

theorem box_bound (h : x ∈ boxAt X z) (hz : z ∈ polydisc) : carries (bounds X) x :=
  fun i => Grid.Model.Holds.disc (h i) (Grid.basis_unit hz) (Grid.base_weight _)

theorem bump_valid (h : x ∈ boxAt X z)
    (v : ∀ i, ‖y i-x i‖ ≤ value r*realV w i) : y ∈ boxAt (bump X r w) z := by
  intro i
  apply (Grid.triangle _ (x i) _).trans
  change _ ≤ value ((X i).r + up r (w i))
  rw [value_add,add_comm]
  exact add_le_add (h i) ((v i).trans (up_bound _ _).1)

theorem start_valid (k : Kind) (c : Cell) (big : Bool) (hz : z ∈ polydisc) :
    agrees (startBlocks k (inputs big c)) z (initial c k big z) := by
  have t := inputs_valid hz big c
  cases k
  · exact peak_valid hz (t 0) (t 1) (t 2) (t 3) false
  · exact peak_valid hz (t 0) (t 1) (t 2) (t 3) true
  · exact bottom_valid hz (t 0) (t 1) (t 2) (t 3)
  · exact crossing_valid hz (t 0) (t 1) (t 2) (t 3)

theorem initial_ok {c : Cell} {k : Kind} {big : Bool}
    (test : allOK (startBlocks k (inputs big c)) = true)
    (hz : z ∈ polydisc) :
    initial c k big z ∈ boxAt (raw (startBlocks k (inputs big c))) z :=
  (start_valid k c big hz).toBox test

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Constants, center and scale are evaluated using integer input models on the same chart as the initial conditions. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure System where
  center : BVec
  weight : Block
  shiftB : Block
  centered : Bool

namespace System

def build (k : Kind) (z : BVec) : System :=
  let b := z 0
  let center : BVec := ![eqP b,eqQ b,eqQ b,eqV b]
  match k with
  | .plain | .up => ⟨fun _ => nilB,uni,eqH b,false⟩
  | .scaled => ⟨center,z 1,nilB,true⟩
  | .minimum => ⟨center,eqA b (z 1),nilB,true⟩

def good (p : System) := allOK p.center && p.weight.ok && p.shiftB.ok

def params (p : System) : Parameters :=
  ⟨dD,eD,fD,gD,kD,mD,bounds (raw p.center),p.weight.out.enclosure⟩

def fromBox (C : Cell) (k : Kind) (big : Bool) := build k (inputs big C)
def check (C : Cell) (k : Kind) (big : Bool) :=
  let d := denom (inputs big C 0)
  (fromBox C k big).good && d.ok && d.separated

structure Valid (a : System) (z : CVec) (c : Comparison.Chart) : Prop where
  center : agrees a.center z ![c.p,c.q,c.q,c.v]
  weight : a.weight.Gives z c.scale
  shiftB : a.shiftB.Gives z c.h
  gain : c.gain = (if a.centered then 0 else 1)
  data : a.params.Valid c

variable {z : CVec} {C : Cell} {k : Kind} {big : Bool}

theorem correct (p : check C k big = true) (hz : z ∈ polydisc) :
    (fromBox C k big).Valid z (config C k big z) := by
  let a := fromBox C k big
  let c := config C k big z
  have t := inputs_valid hz big C
  have ok := p
  simp only [check,good,Bool.and_eq_true] at ok
  have den := (denominator_valid hz (t 0)).sep hz ok.1.2 ok.2
  have cen : agrees a.center z ![c.p,c.q,c.q,c.v] := by
    intro i
    cases k
    · fin_cases i <;> exact nilB_valid z
    · fin_cases i
      · exact p_valid hz (t 0)
      · exact q_valid hz (t 0)
      · exact q_valid hz (t 0)
      · exact v_valid hz (t 0)
    · fin_cases i
      · exact p_valid hz (t 0)
      · exact q_valid hz (t 0)
      · exact q_valid hz (t 0)
      · exact v_valid hz (t 0)
    · fin_cases i <;> exact nilB_valid z
  have w : a.weight.Gives z c.scale := by
    cases k
    · exact uni_valid z
    · exact t 1
    · exact a_valid hz (t 0) (t 1)
    · exact uni_valid z
  refine ⟨cen,w,?_,?_,?_,?_,?_,?_,?_,?_,
    box_bound (cen.toBox ok.1.1.1.1) hz,
    Grid.Model.Holds.disc (w ok.1.1.1.2) (Grid.basis_unit hz) (Grid.base_weight _),
    complex_gain k den⟩
  · cases k
    · exact h_valid hz (t 0)
    · exact nilB_valid z
    · exact nilB_valid z
    · exact h_valid hz (t 0)
  · cases k <;> rfl
  · cases k <;> exact dD_valid
  · cases k <;> exact eD_valid
  · cases k <;> exact fD_valid
  · cases k <;> exact gD_valid
  · cases k <;> exact kD_valid
  · cases k <;> exact mD_valid

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.complex_sum
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.complex_balance
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.complex_gain
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.complex_jac
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.nominal_expr
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.nominal_real
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.nonnegative_stamp
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Ticks.valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.wider
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.dot_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.real_cap
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.physical
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.jacobian
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.jac
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.action_cap
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.costs_pos
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.drift_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.tube_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.jerk_pos
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Amplitude.correct
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Amplitude.At.cert
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Amplitude.At.guard
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.shift_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.Gives.times
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.Gives.inv
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.Gives.div
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.dD_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.kD_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.gD_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.mD_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.p_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.a_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.quad_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.row_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.profile_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.axis_weight
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.axis_holds
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.centerD_holds
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.widthD_holds
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.inputs_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.den_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.peak_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.bottom_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.crossing_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.box_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.bump_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.start_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.initial_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.correct
```

### File `results/AASReturn.lean`

```lean
/-
Verification of the terminal section tests for all five groups.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
A ledger provides integer witnesses for each nonexcluded leaf, with
an explicit input box, clock, terminal states and correction. The
relation L is for checking all the proposed integration steps.
-/
import AASProgram

set_option format.width 180

/-! Evaluation of the quadratic vector field and the acceleration component used at a section. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace System

def sum (x : BVec) : Block :=
  (((x 0).add (Block.scalar kD (x 1))).add (x 2)).add (Block.scalar mD (x 3))

def phy (a : System) (x : BVec) : BVec :=
  fun i => (a.center i).add (a.weight.times (x i))

def eval (a : System) (x : BVec) : BVec :=
  let y := a.phy x
  let v := if a.centered then nilB else x 0
  ![v.sub ((y 0).times (sum x)),
    ((Block.scalar gD (((y 3).times (x 0)).add ((a.center 0).times (x 3)))).sub
        ((fieldD.add (y 2)).times (x 1))).sub ((a.center 1).times (x 2)),
    Block.scalar eD ((x 1).sub (x 2)),Block.scalar fD (((x 1).sub (x 3)).add a.shiftB)]

def slope (a : System) (x v : BVec) : Block :=
  let y := a.phy x
  ((Block.scalar gD (((y 3).times (v 0)).add ((y 0).times (v 3)))).sub
        ((fieldD.add (y 2)).times (v 1))).sub ((y 1).times (v 2))

variable {a : System} {z u : CVec} {c : Comparison.Chart} {x : BVec}
  (p : a.Valid z c) (hz : z ∈ polydisc) (q : agrees x z u)
include p hz q

theorem Valid.sum : (System.sum x).Gives z (c.form u) :=
  (((q 0).add ((q 1).scalar p.data.k hz)).add (q 2)).add ((q 3).scalar p.data.m hz)

theorem Valid.phy : agrees (a.phy x) z (c.physical u) := by
  intro i
  have t := (p.center i).add (p.weight.times (q i) hz)
  fin_cases i <;> exact t

theorem Valid.eval : agrees (a.eval x) z (c.field u) := by
  have y := p.phy hz q
  have e : (if a.centered then nilB else x 0).Gives z (c.gain*u 0) := by
    rw [p.gain]
    cases a.centered <;> simp only [Bool.false_eq_true,if_false,if_true,zero_mul,one_mul]
    · exact q 0
    · exact nilB_valid z
  intro i
  fin_cases i
  · exact e.sub ((y 0).times (p.sum hz q) hz)
  · have w : (fieldD.add (a.phy x 2)).Gives z (c.d+c.q+c.scale*u 2) := by
      rw [add_assoc]
      exact (Block.disc p.data.d).add (y 2)
    exact (((((y 3).times (q 0) hz).add ((p.center 0).times (q 3) hz)).scalar
      p.data.g hz).sub (w.times (q 1) hz)).sub ((p.center 1).times (q 2) hz)
  · exact ((q 1).sub (q 2)).scalar p.data.e hz
  · exact (((q 1).sub (q 3)).add p.shiftB).scalar p.data.f hz

theorem Valid.slope : (a.slope x (a.eval x)).Gives z (c.accel u 1) := by
  have y := p.phy hz q
  have v := p.eval hz q
  have e : c.accel u 1 =
      c.g*(c.physical u 3*c.field u 0+c.physical u 0*c.field u 3)-
      (c.d+c.physical u 2)*c.field u 1-c.physical u 1*c.field u 2 := by
    simp [Chart.accel,Chart.jac,Chart.linear,Chart.linJac,Chart.physical,applyC,Fin.sum_univ_succ]
    ring
  rw [e]
  exact (((((y 3).times (v 0) hz).add ((y 0).times (v 3) hz)).scalar p.data.g hz).sub
    (((Block.disc p.data.d).add (y 2)).times (v 1) hz)).sub ((y 1).times (v 2) hz)

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The order-zero center and tube tests use the same polynomial values as the four-dimensional equation. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace System

def terminal (a : System) (X : PMVec) (w : ZVec) : Amplitude :=
  let v := a.eval (liftPM X)
  ⟨a.params,bounds X,bounds (raw v),(a.slope (liftPM X) v).out.enclosure,w⟩

def ready (a : System) (X : PMVec) : Bool :=
  let v := a.eval (liftPM X)
  allOK v && (a.slope (liftPM X) v).ok

variable {a : System} {z u : CVec} {c : Comparison.Chart} {X : PMVec}
  (p : a.Valid z c) (hz : z ∈ polydisc) (q : u ∈ boxAt X z)
include p hz q

theorem Valid.terminal (d : a.ready X = true) (w : ZVec) :
    (a.terminal X w).At c u := by
  obtain ⟨v,s⟩ := (Bool.and_eq_true _ _).mp d
  have t := lift_valid q
  exact ⟨p.data,box_bound q hz,box_bound ((p.eval hz t).toBox v) hz,
    Grid.Model.Holds.disc (p.slope hz t s) (Grid.basis_unit hz) (Grid.base_weight _)⟩

theorem Valid.guard (d : a.ready X = true) {w : ZVec} {r : ℤ}
    (b : (a.terminal X w).guard r = true) :
    ∃ (ρ M : ℝ) (w k : Vec), 0.00199 ≤ ρ ∧ ρ ≤ 1 ∧ 0 ≤ M ∧
      TimeTube c u ρ M w k ∧ (c.accel u 1).re + ρ*M < 0 :=
  ⟨_,_,_,_,(p.terminal hz q d w).guard b⟩

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Reading a peak at the end of the corrected flight. The crossing chart has unit denominator for the ratio. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def outPlain (skip : Bool) (b r : Block) (x : BVec) : BVec :=
  let a := (x 1).sub (eqQ b)
  let s := ((x 1).sub (x 2)).times a.inv
  let v := (x 1).add (eqH b)
  let t := ((v.sub (x 3)).times a.inv).div v
  ![if skip then a else a.div r,a,s.sub (profileS b a),t.sub (profileT b a)]

def outCentered (b m : Block) (x : BVec) : BVec :=
  let a := m.times (x 1)
  let s := ((x 1).sub (x 2)).times (x 1).inv
  let t := (((x 1).sub (x 3)).times (x 1).inv).div ((eqV b).add a)
  ![x 1,a,s.sub (profileS b a),t.sub (profileT b a)]

def exitBlocks (k : Kind) (z x : BVec) : BVec :=
  match k with
  | .plain => outPlain false (z 0) (z 1) x
  | .scaled => outCentered (z 0) (z 1) x
  | .minimum => outCentered (z 0) (eqA (z 0) (z 1)) x
  | .up => outPlain true (z 0) (z 1) x

def reading (x : BVec) : Output := ⟨(x 1).out,(x 2).out,(x 3).out,(x 0).out⟩

theorem reading_get (x : BVec) (i : Fin 4) : (reading x).get i = raw x i := by
  fin_cases i <;> rfl

variable {b r : Block} {x : BVec} {z y : CVec} {u v : ℂ}
  (hz : z ∈ polydisc) (hb : b.Gives z u) (hr : r.Gives z v) (q : agrees x z y)
include hz hb hr q

theorem outPlain_valid (skip : Bool) :
    agrees (outPlain skip b r x) z (plainOut u (cQ u) (cH u) (if skip then 1 else v) y) := by
  have a := (q 1).sub (q_valid hz hb)
  have f := profile_valid hz hb a
  have i := a.inv hz
  have t := (q 1).add (h_valid hz hb)
  intro j
  fin_cases j
  · have e : (if skip then (x 1).sub (eqQ b) else ((x 1).sub (eqQ b)).div r).Gives
        z ((y 1-cQ u)/(if skip then 1 else v)) := by
      cases skip
      · exact a.div hr hz
      · rw [if_pos rfl,if_pos rfl,div_one]
        exact a
    exact e
  · exact a
  · exact (((q 1).sub (q 2)).times i hz).sub f.1
  · exact ((((t.sub (q 3)).times i hz).div t hz)).sub f.2

theorem outCentered_valid :
    agrees (outCentered b r x) z (centeredOut u (cV u) v y) := by
  have a := hr.times (q 1) hz
  have f := profile_valid hz hb a
  have i := (q 1).inv hz
  intro j
  fin_cases j
  · exact q 1
  · exact a
  · exact (((q 1).sub (q 2)).times i hz).sub f.1
  · exact ((((q 1).sub (q 3)).times i hz).div ((v_valid hz hb).add a) hz).sub f.2

omit hb hr in
theorem exit_valid (c : Cell) (k : Kind) (big : Bool) :
    agrees (exitBlocks k (inputs big c) x) z (k.exit (decode big c z) y) := by
  have p := inputs_valid hz big c
  cases k
  · exact outPlain_valid hz (p 0) (p 1) q false
  · exact outCentered_valid hz (p 0) (p 1) q
  · exact outCentered_valid hz (p 0) (a_valid hz (p 0) (p 1)) q
  · exact outPlain_valid hz (p 0) (p 1) q true

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Finite separation checks on the rational expressions of the enlarged chart. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def safe (u : Block) := u.ok && u.separated

theorem avoids {z : CVec} {u : Block} {x : ℂ} (hz : z ∈ polydisc)
    (g : u.Gives z x) (h : safe u = true) : x ≠ 0 :=
  g.sep hz ((Bool.and_eq_true _ _).mp h).1 ((Bool.and_eq_true _ _).mp h).2

def entries (b a t : Block) :=
  safe (denom b) && safe (a.add (Block.ofDisc twoD)) && safe (denBranch b a (wBranch b a t))

def departures (f : Bool) (b a y : Block) :=
  let u := if f then y else y.sub (eqQ b)
  let v := if f then (eqV b).add (a.times y) else y.add (eqH b)
  let m := if f then a.times y else y.sub (eqQ b)
  safe u && safe v && safe (m.add (Block.ofDisc twoD))

theorem separated {b a : Block} {x v : ℂ} {y z : CVec} {Y : BVec}
    {f : Bool} (hz : z ∈ polydisc) (hb : b.Gives z x) (ha : a.Gives z v)
    (q : agrees Y z y) (t : departures f b a (Y 1) = true) :
    outputU f x y ≠ 0 ∧ outputV f x v y ≠ 0 ∧ outputA f x v y + 2 ≠ 0 := by
  simp only [departures,Bool.and_eq_true] at t
  cases f
  · have g := (q 1).sub (q_valid hz hb)
    exact ⟨avoids hz g t.1.1,avoids hz ((q 1).add (h_valid hz hb)) t.1.2,
      avoids hz (g.add (Block.disc two)) t.2⟩
  · have g := ha.times (q 1) hz
    exact ⟨avoids hz (q 1) t.1.1,avoids hz ((v_valid hz hb).add g) t.1.2,
      avoids hz (g.add (Block.disc two)) t.2⟩

def domainTest (C : Cell) (f : Bool) (r : ℤ) (X : PMVec) (w : ZVec) : Bool :=
  let p := inputs true C
  entries (p 0) (p 1) (p 3) && departures f (p 0) (p 1) (liftPM (bump X r w) 1)

theorem domain_valid {C : Cell} {f : Bool} {r : ℤ} {X : PMVec} {w : ZVec}
    (t : domainTest C f r X w = true) :
    Domain C f (value r) (boxAt X) (realV w) := by
  simp only [domainTest,entries,Bool.and_eq_true] at t
  have out (z) (hz : z ∈ expanded (value r) (boxAt X) (realV w)) :
      outputU f (decode true C z.1 0) z.2 ≠ 0 ∧
      outputV f (decode true C z.1 0) (decode true C z.1 1) z.2 ≠ 0 ∧
      outputA f (decode true C z.1 0) (decode true C z.1 1) z.2+2 ≠ 0 := by
    obtain ⟨h,u,a,b⟩ := hz
    have d := inputs_valid h true C
    exact separated h (d 0) (d 1) (lift_valid (bump_valid a b)) t.2
  refine ⟨?_,?_,?_,fun z hz => (out z hz).1,fun z hz => (out z hz).2.1,fun z hz => (out z hz).2.2⟩
  · intro z hz
    exact avoids hz (denominator_valid hz (inputs_valid hz true C 0)) t.1.1.1
  · intro z hz
    exact avoids hz ((inputs_valid hz true C 1).add (Block.disc two)) t.1.1.2
  · intro z hz
    have d := inputs_valid hz true C
    exact avoids hz (den_valid hz (d 0) (d 1) (d 3)) t.1.2

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Data common to all five groups of the calculation. The clock terms are stored last step first. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def first (C : Cell) (k : Kind) (big : Bool) := startBlocks k (inputs big C)

def interior (C : Cell) := decide (∀ i, (interval C i).l < (interval C i).h)

theorem widths {C : Cell} (valid : interior C = true) :
    ∀ i, 0 < enlargedWidth C.lo C.hi i := by
  simp only [interior,decide_eq_true_eq] at valid
  intro i
  have x : (interval C i).l/(baseS:ℝ) < (interval C i).h/(baseS:ℝ) :=
    div_lt_div_of_pos_right (by exact_mod_cast valid i) (by norm_num [baseS])
  rw [enlargedWidth,(endpoints C i).1,(endpoints C i).2]
  split <;> linarith

structure Trip where
  ts : List Terms
  T : PM
  X : PMVec
  w : ZVec

namespace Trip

def last (t : Trip) := bump t.X t.T.r t.w
def out (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  exitBlocks k (inputs big C) (liftPM t.last)
def amp (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  (System.fromBox C k big).terminal t.X t.w

structure Tests (t : Trip) (C : Cell) (k : Kind) (big : Bool) : Prop where
  valid : interior C = true
  check : System.check C k big = true
  start : allOK (first C k big) = true
  clock : Ticks t.ts t.T.a
  later : 0 < t.T.enclosure.c-t.T.enclosure.r
  ready : (System.fromBox C k big).ready t.X = true
  correction : (t.amp C k big).correction t.T.r = true
  read : allOK (t.out C k big) = true

noncomputable section

def Routed (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  Schedule (config C k big) (boxAt (raw (first C k big))) (t.ts.map nominal) (boxAt t.X)

variable {C : Cell} {t : Trip} {k : Kind} {big : Bool} (a : t.Tests C k big)
include a

theorem Tests.pos : 0 < value t.T.r := by
  have v := (Bool.and_eq_true _ _).mp a.correction
  simp only [tubeTest,decide_eq_true_eq] at v
  exact value_pos.mpr v.1.1

theorem Tests.terminal (z) (hz : z ∈ polydisc) (u) (hu : u ∈ boxAt t.X z) :
    (t.amp C k big).At (config C k big z) u :=
  (System.correct a.check hz).terminal hz hu a.ready _

theorem Tests.output (z) (hz : z ∈ polydisc) (u) (hu : u ∈ boxAt t.X z)
    (y : CVec) (hy : ∀ i, ‖y i-u i‖ ≤ value t.T.r*realV t.w i) (i : Fin 4) :
    Grid.Encloses ((reading (t.out C k big)).get i) z (resultAt C k big i z y) := by
  rw [reading_get]
  exact ((exit_valid hz (lift_valid (bump_valid hu hy)) C k big).toBox a.read) i

end
end Trip

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Passing from the terminal tests and a schedule to each of the two kinds of return certificate. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace Trip
variable {C : Cell} {t : Trip} {k : Kind} {big : Bool}

theorem travels (a : t.Tests C k false) (p : t.Routed C k false) :
    ∃ q : Travel, Program C k q ∧ q.P = reading (t.out C k false) := by
  obtain ⟨slope,second,first0,strict,room⟩ := Amplitude.correct a.correction
  have h (z) (hz : z ∈ polydisc) (u) (hu : u ∈ boxAt t.X z) :=
    (a.terminal z hz u hu).cert a.correction
  let d := t.amp C k false
  let q : Travel :=
    ⟨t.T,reading (t.out C k false),value (steep d.s),value (d.jerk t.T.r),
      value (d.v 1).cap,value t.T.r,config C k false,initial C k false,
      boxAt (raw (first C k false)),boxAt t.X,t.ts.map nominal,realV t.w,
      realV (d.cost t.T.r),value_pos.mpr a.later,rfl,a.pos,slope,second,first0,strict,room,
      fun _ hz => initial_ok a.start hz,p,
      fun z hz u hu => (h z hz u hu).1,
      fun z hz u hu => (h z hz u hu).2.1,
      fun z hz u hu => (h z hz u hu).2.2⟩
  exact ⟨q,⟨widths a.valid,rfl,rfl,fun _ hv => a.clock.valid (widths a.valid) hv false,a.output⟩,rfl⟩

structure Extra (t : Trip) (d : Record) (f : Bool) : Prop where
  domain : domainTest d.cell f t.T.r t.X t.w = true
  time : t.T = d.time
  model : ∀ i, i ≠ 0 → (reading (t.out d.cell (peakKind f) true)).get i = d.out.get i
  endcheck : (System.fromBox d.cell (peakKind f) true).ready t.last = true
  guard : ∃ (ρ : ℤ) (w : ZVec),
    ((System.fromBox d.cell (peakKind f) true).terminal t.last w).guard ρ = true

theorem flight {d : Record} {f : Bool} (a : t.Tests d.cell (peakKind f) true)
    (p : t.Routed d.cell (peakKind f) true) (b : t.Extra d f) :
    Nonempty (Flight d) := by
  obtain ⟨slope,second,first0,strict,room⟩ := Amplitude.correct a.correction
  have h (z) (hz : z ∈ polydisc) (u) (hu : u ∈ boxAt t.X z) :=
    (a.terminal z hz u hu).cert a.correction
  let e := t.amp d.cell (peakKind f) true
  refine ⟨⟨f,value (steep e.s),value (e.jerk t.T.r),value (e.v 1).cap,value t.T.r,
    boxAt (raw (first d.cell (peakKind f) true)),boxAt t.X,t.ts.map nominal,
    realV t.w,realV (e.cost t.T.r),by rw [b.time],slope,second,first0,strict,room,
    domain_valid b.domain,fun _ hz => initial_ok a.start hz,p,
    fun z hz u hu => (h z hz u hu).1,fun z hz u hu => (h z hz u hu).2.1,
    fun z hz u hu => (h z hz u hu).2.2,?_,?_,?_⟩⟩
  · intro z hz u hu y hy
    obtain ⟨ρ,w,g⟩ := b.guard
    exact (System.correct a.check hz).guard hz (bump_valid hu hy) b.endcheck g
  · intro z hz u hu y hy i n
    rw [←b.model i n]
    exact a.output z hz u hu y hy i
  · intro v hv
    rw [←b.time]
    exact a.clock.valid (widths a.valid) hv.1 true

end Trip

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A finite list of integer comparisons binds each ordinary output to a prechecked envelope. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def floor (p : PM) := p.enclosure.c-p.enclosure.r
def ceil (p : PM) := p.enclosure.c+p.enclosure.r

def inside (x : Envelope) (p : Output) :=
  decide (x.al ≤ floor p.a ∧ ceil p.a ≤ x.ah ∧
    -x.s ≤ floor p.s ∧ ceil p.s ≤ x.s ∧ -x.t ≤ floor p.t ∧ ceil p.t ≤ x.t ∧
    x.rl ≤ floor p.ratio ∧ ceil p.ratio ≤ x.rh)

def starts (x : Envelope) (C : Cell) :=
  decide ((x.beta:ℤ)*1000000000000 ≤ C.beta.l)

theorem inside_valid {x : Envelope} {p : Output} (t : inside x p = true) : x.bounds p := by
  simp only [inside,decide_eq_true_eq] at t
  obtain ⟨l,h,s,u,v,w,i,j⟩ := t
  exact ⟨value_le.mpr l,value_le.mpr h,(Grid.value_neg x.s).symm.le.trans (value_le.mpr s),
    value_le.mpr u,(Grid.value_neg x.t).symm.le.trans (value_le.mpr v),value_le.mpr w,
    value_le.mpr i,value_le.mpr j⟩

theorem starts_valid {x : Envelope} {C : Cell} (t : starts x C = true) :
    number x.beta ≤ C.lo.1 := by
  simp only [starts,decide_eq_true_eq] at t
  have v : (x.beta:ℝ)*1000000000000 ≤ C.beta.l := by exact_mod_cast t
  norm_num [Cell.lo,number,baseS]
  linarith only [v]

abbrev Link := Trip → Cell → Kind → Bool → Prop
def Sound (L : Link) := ∀ {t C k b}, Trip.Tests t C k b → L t C k b → t.Routed C k b
def Sent (L : Link) (C : Cell) (k : Kind) (x : Envelope) :=
  ∃ t : Trip, t.Tests C k false ∧ L t C k false ∧ inside x (reading (t.out C k false)) = true
def Enter (L : Link) (C : Cell) (k : Kind) (T : List Envelope) :=
  ∃ x ∈ T, starts x C = true ∧ Sent L C k x
def InnerRun (L : Link) (d : Record) :=
  ∃ (t : Trip) (f : Bool), t.Tests d.cell (peakKind f) true ∧ L t d.cell (peakKind f) true ∧ t.Extra d f

variable {L : Link} {C : Cell} {k : Kind} (h : Sound L)
include h

theorem receive {x : Envelope} (p : Sent L C k x) :
    ∃ q : Travel, Program C k q ∧ x.bounds q.P := by
  obtain ⟨t,a,b,v⟩ := p
  obtain ⟨q,y,w⟩ := Trip.travels a (h a b)
  exact ⟨q,y,w.symm ▸ inside_valid v⟩

theorem entered {T : List Envelope} (p : Enter L C k T) :
    ∃ q : Travel, Program C k q ∧ ∃ x ∈ T, number x.beta ≤ C.lo.1 ∧ x.bounds q.P := by
  obtain ⟨x,u,v,w⟩ := p
  obtain ⟨q,t,a⟩ := receive h w
  exact ⟨q,t,x,u,starts_valid v,a⟩

theorem arrived {d : Record} (p : InnerRun L d) : Nonempty (Flight d) := by
  obtain ⟨t,f,a,b,v⟩ := p
  exact Trip.flight a (h a b) v

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Assembly on the actual finite tree. The relation L represents the check on a proposed step list. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Plans

structure Ledger (L : Link) (records : Collection) : Prop where
  minimum : ∀ C, Tree.includes C trough troughRoot → Enter L C .minimum minima
  upward : ∀ C, Tree.includes C upward upwardRoot → Enter L C .up upwardLimits
  transfers : ∀ j ∈ jobs, ∀ C ∈ j.plan.boxes j.root,
    ∃ f, Sent L C (peakKind f) (transferLimit j)
  below : ∀ r ∈ rows, ∀ C ∈ (below r).boxes (rootAt r (lowStrip r)),
    ∃ f, Sent L C (peakKind f) (belowLimit r)
  above : ∀ r ∈ rows, ∀ C ∈ (above r).boxes (rootAt r (highStrip r)),
    ∃ f, Sent L C (peakKind f) (aboveLimit r)
  core : ∀ d ∈ records, ∀ x ∈ d.2, InnerRun L x

theorem Ledger.resolve {L : Link} {records : Collection}
    (b : Ledger L records) (h : Sound L) : Integration records := by
  refine ⟨⟨fun C m => entered h (b.minimum C m),fun C m => entered h (b.upward C m),
    ?_,?_,?_⟩,fun d u x p => arrived h (b.core d u x p)⟩
  · intro j hj C m
    obtain ⟨f,u⟩ := b.transfers j hj C m
    obtain ⟨q,a,v⟩ := receive h u
    exact ⟨q,f,a,v⟩
  · intro r hr C m
    obtain ⟨f,u⟩ := b.below r hr C m
    obtain ⟨q,a,v⟩ := receive h u
    exact ⟨q,f,a,v⟩
  · intro r hr C m
    obtain ⟨f,u⟩ := b.above r hr C m
    obtain ⟨q,a,v⟩ := receive h u
    exact ⟨q,f,a,v⟩

theorem route_sound : Sound Trip.Routed := fun _ h => h

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_ledger {L : Checks.Link} (h : Checks.Sound L) (d : Checks.Ledger L Data.exports) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_integration (d.resolve h)
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.wide_of_ledger
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.eval
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.slope
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.terminal
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.guard
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.reading_get
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.exit_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.avoids
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.separated
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.domain_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.widths
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.Tests.pos
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.Tests.terminal
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.Tests.output
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.travels
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.flight
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.inside_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.starts_valid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.receive
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.entered
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.arrived
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Ledger.resolve
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.route_sound
```

### File `results/AASMatrix.lean`

```lean
/-
The integer fundamental polynomial, matrix exponential integral and error budget.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
Includes the diagonal comparison, conversion to Bernstein coefficients,
high-order terms, and the final strict nonlinear radius test.
Neither the guessed time nor earlier iterates of the radius enter the proof.
-/
import AASReturn

set_option format.width 180

/-! The action of an integer matrix, with one directed rounding per product. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (scale value_sum)

def action (A : ZMat) (v : ZVec) : ZVec :=
  fun i => ∑ j, up (A i j) (v j)

def product (A B : ZMat) : ZMat :=
  fun i j => action A (fun k => B k j) i

theorem action_bound (A : ZMat) (v : ZVec) (i : Fin 4) :
    act (realM A) (realV v) i ≤ value (action A v i) := by
  rw [action,Grid.value_sum]
  exact Finset.sum_le_sum fun j _ => (up_bound (A i j) (v j)).1

theorem product_bound (A B : ZMat) (i j : Fin 4) :
    prod (realM A) (realM B) i j ≤ value (product A B i j) :=
  action_bound A (fun k => B k j) i

theorem scale_mul (n : ℤ) : value (n*scale) = n := by
  rw [value,Int.cast_mul,mul_div_cancel_right₀ _ Grid.scale_real.ne']

theorem nat_mul (n : ℕ) (k : ℤ) : value ((n:ℤ)*k) = n*value k := by
  rw [value,Int.cast_mul,Int.cast_natCast,value,mul_div_assoc]

theorem nat_ticks (n : ℕ) : value (n:ℤ) = n*Grid.mesh := by
  simpa only [mul_one,Grid.value_one] using nat_mul n 1

def acceptableRows (C : ZMat) :=
  decide (∀ i, (∀ j, 0 ≤ C i j) ∧ ∑ j, C i j ≤ 15*scale)

theorem rows_ok {C : ZMat} (h : acceptableRows C = true) : Valid (realM C) := by
  simp only [acceptableRows,decide_eq_true_eq] at h
  refine ⟨fun i j => value_nonneg.mpr ((h i).1 j),?_⟩
  intro i
  have v := value_le.mpr (h i).2
  rw [value_sum,scale_mul] at v
  norm_num at v
  exact v

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A fixed signed approximation of the exponential integral. Each term is an integer ceiling, including terms with negative sign. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (scale larger larger_bound value_sum)

def weightTick (i j : ℕ) :=
  larger ((-1:ℤ)^i * scale) ((i.factorial*j.factorial*(i+j+1):ℕ):ℤ)

def tailTick := larger (6*scale) ((17:ℕ).factorial:ℤ)

theorem weight_ok (i j : ℕ) : term i j ≤ value (weightTick i j) := by
  let d := i.factorial*j.factorial*(i+j+1)
  have pd : 0 < (d:ℤ) := by
    exact_mod_cast Nat.mul_pos (Nat.mul_pos (Nat.factorial_pos i) (Nat.factorial_pos j))
      (Nat.succ_pos (i+j))
  have h := (larger_bound ((-1:ℤ)^i * scale) pd).1
  rw [scale_mul] at h
  simp only [Int.cast_pow,Int.cast_neg,Int.cast_one,Int.cast_natCast] at h
  unfold term
  rw [←Nat.cast_mul,←Nat.cast_mul]
  exact h

theorem tail_ok : 6 / ((17:ℕ).factorial:ℝ) ≤ value tailTick := by
  have h := (larger_bound (6*scale) (show 0 < ((17:ℕ).factorial:ℤ) by decide)).1
  rw [scale_mul,Int.cast_natCast,Int.cast_ofNat] at h
  exact h

def nest (C : ZMat) : ℕ → ZMat
  | 0 => fun _ _ => tailTick
  | n+1 => fun i j => (if i = j then ∑ l ∈ Finset.range 19, weightTick l (15-n) else 0)
      + product C (nest C n) i j

def intMatrix (C : ZMat) := nest C 16

theorem nest_ok (C : ZMat) :
    Horner (realM C) (fun n => realM (nest C n)) (fun i j => value (weightTick i j)) := by
  refine ⟨fun _ _ => tail_ok,fun j _ i _ => weight_ok i j,?_⟩
  intro n _ i j
  change _ ≤ value (nest C (n+1) i j)
  rw [nest,value_add,inc]
  refine add_le_add ?_ (product_bound C (nest C n) i j)
  by_cases e : i = j <;> simp only [e,if_true,if_false,
    value_sum,Grid.value_zero,le_refl]

theorem intMatrix_ok (C : ZMat) : Integrated (realM C) (realM (intMatrix C)) :=
  ⟨_,_,nest_ok C,rfl⟩

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Integer inequalities for the self-consistent error bound. Only the successful outer radius is used. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure Account where
  C : ZMat
  P : ZMat
  L : ZMat
  R : ZMat
  input : ZVec
  head : ZVec
  defect : ZVec
  force : ZVec
  q : ZVec
  u : ℤ
  outer : ZVec
  radius : ZVec

namespace Account
variable (a : Account)

def H := intMatrix a.C

noncomputable def budget : Budget :=
  ⟨realM a.C,realM a.H,realM a.P,realM a.L,realM a.R,realV a.input,realV a.head,
    realV a.defect,realV a.force,realV a.q,value a.u,realV a.outer,realV a.radius⟩

def good := acceptableRows a.C && decide (
  0 ≤ a.u ∧ ∀ i, 0 ≤ a.force i ∧ 0 ≤ a.q i ∧
    action a.P a.input i ≤ a.head i ∧
    a.defect i + action a.L a.input i + action a.R a.head i ≤ a.force i ∧
    action a.H a.force i + up a.u (action a.H a.q i) ≤ a.radius i ∧
    a.radius i < a.outer i)

theorem validated {a : Account} (d : a.good = true) : a.budget.Validated := by
  simp only [good,Bool.and_eq_true,decide_eq_true_eq] at d
  obtain ⟨rows,pu,p⟩ := d
  have pos := value_nonneg.mpr pu
  refine ⟨rows_ok rows,intMatrix_ok _,fun i => value_nonneg.mpr (p i).1,pos,
    fun i => value_nonneg.mpr (p i).2.1,?_,?_,?_,fun i => value_lt.mpr (p i).2.2.2.2.2⟩
  · intro i
    exact (action_bound a.P a.input i).trans (value_le.mpr (p i).2.2.1)
  · intro i
    have e := value_le.mpr (p i).2.2.2.1
    rw [value_add,value_add] at e
    exact (add_le_add (add_le_add le_rfl (action_bound a.L a.input i))
      (action_bound a.R a.head i)).trans e
  · intro i
    have e := value_le.mpr (p i).2.2.2.2.1
    rw [value_add] at e
    exact (add_le_add (action_bound a.H a.force i)
      ((mul_le_mul_of_nonneg_left (action_bound a.H a.q i) pos).trans
        (up_bound a.u _).1)).trans e

end Account

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Disc coefficients of the time-dependent Jacobian and a proposed real polynomial for the fundamental matrix. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (scale value_sum)

structure LinearData where
  J : ℕ → DMat
  D : ℕ → ZMat

namespace LinearData
variable (F : LinearData)

def A (l : ℕ) : ZMat := fun i j => (F.J l i j).c
def R (l : ℕ) : ZMat := fun i j => (F.J l i j).r
def start := decide (∀ i j, F.D 0 i j = if i = j then scale else 0)
def sigma (i j : Fin 4) := ∑ l ∈ Finset.range 16, F.R l i j
def diag (i : Fin 4) := F.A 0 i i + ∑ l ∈ Finset.range 15, max 0 (F.A (l+1) i i)
def off (i j : Fin 4) := ∑ l ∈ Finset.range 16, |F.A l i j|
def endpoint : ZMat := fun i j => ∑ l ∈ Finset.range 13, F.D l i j

def valid (b : Account) := F.start && decide (∀ i,
  F.diag i + F.sigma i i + scale ≤ b.C i i ∧ ∀ j,
    F.sigma i j ≤ b.R i j ∧ (j ≠ i → F.off i j + F.sigma i j ≤ b.C i j))

noncomputable def mat (X : ℕ → CMat) : Coefficients :=
  ⟨X,fun l => realM (F.A l),fun l => realM (F.D l),fun l => realM (F.R l)⟩

theorem at_one (X : ℕ → CMat) : (F.mat X).endpoint = realM F.endpoint := by
  funext i j
  exact (value_sum _ fun l => F.D l i j).symm

theorem identity {F : LinearData} (p : F.start = true) (X : ℕ → CMat) :
    (F.mat X).transport 0 = unitMat := by
  simp only [start,decide_eq_true_eq] at p
  funext i j
  change (value (F.D 0 i j):ℂ) = _
  rw [p,unitMat]
  split <;> simp

theorem coverage {X : ℕ → CMat} (h : ∀ l ≤ 15, covers (F.J l) (X l)) (i j : Fin 4)
    (n : ℕ) (hn : n ≤ 15) :
    ‖(F.mat X).J n i j-((F.mat X).A n i j:ℂ)‖ ≤ (F.mat X).R n i j :=
  h n hn i j

theorem positive_part (x : ℤ) : value (max 0 x) = max 0 (value x) := by
  rcases le_total 0 x with h|h
  · rw [max_eq_right h,max_eq_right (value_nonneg.mpr h)]
  · have e := value_le.mpr h
    rw [Grid.value_zero] at e
    rw [max_eq_left h,max_eq_left e,Grid.value_zero]

theorem sigma_eq (X : ℕ → CMat) (i j : Fin 4) :
    value (F.sigma i j) = spreadSize 15 ((F.mat X).rad i j) :=
  value_sum _ _

theorem diag_eq (X : ℕ → CMat) (i : Fin 4) :
    value (F.diag i) = upperDiag 15 ((F.mat X).central i i) := by
  simp only [diag,value_add,value_sum,positive_part]
  rfl

theorem off_eq (X : ℕ → CMat) (i j : Fin 4) :
    value (F.off i j) = spreadSize 15 (fun l => |(F.mat X).A l i j|) := by
  simp only [off,value_sum,Grid.value_abs]
  rfl

end LinearData

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Bernstein conversion and its rounding allowance for a degree-twelve real matrix polynomial. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (mesh smaller smaller_bound value_sum)

namespace LinearData
variable (F : LinearData)

def factor (x : ℤ) (l k : ℕ) :=
  smaller (((l.choose (k+1)):ℤ)*x) (((12:ℕ).choose (k+1)):ℤ)

def change (i j : Fin 4) (l k : ℕ) := factor (F.D (k+1) i j) l k
def charge (i j : Fin 4) (l : ℕ) :=
  |F.D 0 i j + ∑ k ∈ Finset.range l, F.change i j l k| + l
def converts (a : Account) := decide (∀ i j, ∀ l ∈ Finset.range 13, F.charge i j l ≤ a.P i j)

theorem factor_ok (x : ℤ) {l k : ℕ} (h : l ≤ 12) (e : k < l) :
    |value x*ratio 12 l (k+1) - value (factor x l k)| ≤ mesh := by
  have p := Nat.choose_pos (show k+1 ≤ 12 by omega)
  have g := (smaller_bound (((l.choose (k+1)):ℤ)*x)
    (show 0 < (((12:ℕ).choose (k+1)):ℤ) by exact_mod_cast p)).err
  rw [nat_mul,Int.cast_natCast,mul_comm _ (value x),mul_div_assoc] at g
  exact g

theorem conversion_ok {F : LinearData} {a : Account} (d : F.converts a = true) (X : ℕ → CMat)
    (i j : Fin 4) (l : ℕ) (hl : l ≤ 12) :
    ∃ w : ℕ → ℝ, (∀ k < l, |(F.mat X).D (k+1) i j * ratio 12 l (k+1) - w k| ≤ mesh) ∧
      |(F.mat X).D 0 i j + ∑ k ∈ Finset.range l, w k| + l*mesh ≤ a.budget.P i j := by
  simp only [converts,decide_eq_true_eq] at d
  refine ⟨fun k => value (F.change i j l k),fun k e => factor_ok _ hl e,?_⟩
  have v := value_le.mpr (d i j l (Finset.mem_range.mpr (by omega)))
  rw [charge,value_add,Grid.value_abs,value_add,value_sum,nat_ticks] at v
  exact v

end LinearData

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The fundamental polynomial recurrence. The bound accounts for each directed product, then the division by the next order. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (mesh smaller smaller_bound value_sum)

theorem division_cost (x : ℤ) {n : ℕ} (p : 0 < n) :
    |value x - (n:ℝ)*value (smaller x n)| ≤ n*mesh := by
  have pos : 0 < (n:ℝ) := by exact_mod_cast p
  have t := (smaller_bound x (show 0 < (n:ℤ) by exact_mod_cast p)).err
  rw [Int.cast_natCast] at t
  have e := mul_le_mul_of_nonneg_left t pos.le
  rw [←abs_of_pos pos,←abs_mul,abs_of_pos pos,
    mul_sub,mul_div_cancel₀ _ pos.ne'] at e
  exact e

namespace LinearData
variable (F : LinearData)

def piece (i j : Fin 4) (l s : ℕ) (k : Fin 4) :=
  up (F.A s i k) (F.D (l-s) k j)
def summed (i j : Fin 4) (l : ℕ) :=
  ∑ s ∈ Finset.range (l+1), ∑ k, F.piece i j l s k
def recurrence := decide (∀ i j, ∀ l ∈ Finset.range 12,
    F.D (l+1) i j = smaller (F.summed i j l) ((l+1:ℕ):ℤ))

theorem rounded {F : LinearData} (d : F.recurrence = true) (X : ℕ → CMat)
    (i j : Fin 4) (l : ℕ) (h : l < 12) : (F.mat X).Rounded i j l mesh := by
  simp only [recurrence,decide_eq_true_eq] at d
  refine ⟨fun s k => value (F.piece i j l s k),
    fun s _ k => (up_bound (F.A s i k) (F.D (l-s) k j)).err,?_⟩
  have t := division_cost (F.summed i j l) (Nat.succ_pos l)
  rw [←d i j l (Finset.mem_range.mpr h)] at t
  simp only [summed,value_sum] at t
  exact t

end LinearData

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Accumulated charge for the lower orders and every omitted high-order term of the matrix convolution. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (mesh value_sum)

namespace LinearData
variable (F : LinearData)

def fee : ℤ := ∑ l ∈ Finset.range 12, 5*((l+1:ℕ):ℤ)

def excess (i j : Fin 4) :=
  ∑ l ∈ Finset.range 16, ∑ k, up |F.A l i k|
    (∑ s ∈ Finset.Ico (12-l) 13, |F.D s k j|)

def costOk (a : Account) := decide (∀ i j, fee + F.excess i j ≤ a.L i j)

theorem fee_ok : value fee = Coefficients.residualCost mesh := by
  rw [fee,value_sum,Coefficients.residualCost]
  refine Finset.sum_congr rfl ?_
  intro l _
  have x := nat_ticks (5*(l+1))
  simpa only [Nat.cast_mul,Nat.cast_ofNat] using x

theorem excess_ok (X : ℕ → CMat) (i j : Fin 4) :
    (F.mat X).tailCost i j ≤ value (F.excess i j) := by
  rw [excess,value_sum]
  apply Finset.sum_le_sum
  intro l _
  rw [value_sum]
  apply Finset.sum_le_sum
  intro k _
  have h := (up_bound |F.A l i k| (∑ s ∈ Finset.Ico (12-l) 13, |F.D s k j|)).1
  simp only [value_sum,Grid.value_abs] at h
  exact h

def certify (a : Account) :=
  F.valid a && F.converts a && F.recurrence && F.costOk a

theorem certificate {F : LinearData} {a : Account} (d : F.certify a = true) {X : ℕ → CMat}
    (h : ∀ l ≤ 15, covers (F.J l) (X l)) :
    (F.mat X).Arithmetic a.budget mesh := by
  simp only [certify,valid,costOk,Bool.and_eq_true,decide_eq_true_eq] at d
  obtain ⟨⟨⟨⟨id0,c⟩,cv⟩,r⟩,s⟩ := d
  refine ⟨identity id0 X,F.coverage h,?_,?_,?_,conversion_ok cv X,rounded r X,?_⟩
  · intro i j
    rw [←F.sigma_eq]
    exact value_le.mpr ((c i).2 j).1
  · intro i
    have q := value_le.mpr (c i).1
    rw [value_add,value_add,Grid.value_scale,F.diag_eq X,F.sigma_eq X] at q
    exact q
  · intro i j n
    have q := value_le.mpr (((c i).2 j).2 n)
    rw [value_add,F.off_eq X,F.sigma_eq X] at q
    exact q
  · intro i j
    have q := value_le.mpr (s i j)
    rw [value_add,fee_ok] at q
    exact (add_le_add le_rfl (F.excess_ok X i j)).trans q

end LinearData

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! All coefficients of the time-scaled complex Jacobian, including when a step polynomial takes complex or negative values. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace Parameters
variable (a : Parameters)

def lin (x : DVec) : DMat :=
  ![![(a.form x).neg.add (x 0).neg,a.k.neg.mul (x 0),(x 0).neg,a.m.neg.mul (x 0)],
    ![a.g.mul (x 3),(x 2).neg,(x 1).neg,a.g.mul (x 0)],
    ![zeroD,zeroD,zeroD,zeroD],![zeroD,zeroD,zeroD,zeroD]]

def jacAt (x : DVec) (l : ℕ) :=
  if l = 0 then a.jac x else a.lin (fun i => a.scale.mul (x i))

def timed (x : ℕ → DVec) (h : Disc) (l : ℕ) : DMat :=
  fun i j => h.mul (a.jacAt (x l) l i j)

variable {a} {c : Comparison.Chart} {x : DVec} {u : CVec}
  (p : a.Valid c)
include p

theorem Valid.lin (v : carries x u) : covers (a.lin x) (c.linJac u) := by
  intro i j
  fin_cases i <;> fin_cases j
  · rw [Chart.linJac]
    simp only [sub_eq_add_neg]
    exact (p.form v).minus.plus (v 0).minus
  · exact p.k.minus.times (v 0)
  · exact (v 0).minus
  · exact p.m.minus.times (v 0)
  · exact p.g.times (v 3)
  · exact (v 2).minus
  · exact (v 1).minus
  · exact p.g.times (v 0)
  all_goals exact zero

theorem Valid.timed {X : ℕ → DVec} {Y : ℕ → CVec} {h : Disc} {dt : ℂ}
    (b : h.Holds dt) {l : ℕ} (v : carries (X l) (Y l)) :
    covers (a.timed X h l) (c.jacCoeff Y dt l) := by
  intro i j
  have id : c.linJac (fun i => c.scale*Y l i) i j = c.scale*c.linJac (Y l) i j := by
    fin_cases i <;> fin_cases j <;> simp [Chart.linJac,Chart.form] <;> ring
  by_cases e : l = 0
  · rw [Chart.jacCoeff,if_pos e,mul_assoc,←mul_add,Parameters.timed,jacAt,if_pos e]
    exact b.times (p.jac v i j)
  · rw [Chart.jacCoeff,if_neg e,zero_add,mul_assoc,←id,Parameters.timed,jacAt,if_neg e]
    exact b.times (p.lin (fun k => p.scale.times (v k)) i j)

end Parameters

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Uniform bounds for the bilinear and quadratic terms with one shared rounding for each product. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

theorem upward_mul {x y : ℝ} {a b : ℤ} (s : 0 ≤ x) (t : 0 ≤ y)
    (h : x ≤ value a) (k : y ≤ value b) : x*y ≤ value (up a b) :=
  (mul_le_mul h k t (s.trans h)).trans (up_bound a b).1

def positiveV (x : ZVec) := ∀ i, 0 ≤ realV x i

namespace Parameters
variable (p : Parameters)
def capForm (y : ZVec) := y 0 + up p.k.cap (y 1) + y 2 + up p.m.cap (y 3)
def dual (x y : ZVec) : ZVec :=
  ![up (x 0) (p.capForm y),
    up p.g.cap (up (x 0) (y 3)) + up (x 1) (y 2),0,0]

variable {p} {c : Comparison.Chart} {x y : ZVec} (h : p.Valid c)
include h

theorem Valid.capForm (t : positiveV y) :
    c.formCap (realV y) ≤ value (p.capForm y) := by
  simp only [Chart.formCap,Parameters.capForm,value_add]
  exact add_le_add (add_le_add (add_le_add le_rfl
    (upward_mul (norm_nonneg _) (t 1) h.k.upper le_rfl)) le_rfl)
    (upward_mul (norm_nonneg _) (t 3) h.m.upper le_rfl)

theorem Valid.dual (s : positiveV x) (t : positiveV y) (i : Fin 4) :
    c.bilCap (realV x) (realV y) i ≤ realV (p.dual x y) i := by
  fin_cases i
  · have d : 0 ≤ c.formCap (realV y) :=
      add_nonneg (add_nonneg (add_nonneg (t 0) (mul_nonneg (norm_nonneg _) (t 1))) (t 2))
        (mul_nonneg (norm_nonneg _) (t 3))
    exact upward_mul (s 0) d le_rfl (h.capForm t)
  · change ‖c.g‖*value (x 0)*value (y 3)+value (x 1)*value (y 2) ≤ value (_+_)
    rw [mul_assoc,value_add]
    exact add_le_add (upward_mul (norm_nonneg _) (mul_nonneg (s 0) (t 3)) h.g.upper
      (up_bound _ _).1) (up_bound _ _).1
  · exact Grid.value_zero.symm.le
  · exact Grid.value_zero.symm.le

end Parameters

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Verifying the nonlinear forcing on the successful outer rectangle. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace Account
variable (a : Account)

def excursionZ : ZVec := fun i => a.head i+a.outer i
def nonlinear (p : Parameters) (h : Disc) :=
  decide (up h.cap p.scale.cap ≤ a.u ∧ ∀ i, 0 ≤ a.excursionZ i ∧
    p.dual a.excursionZ a.excursionZ i ≤ a.q i)

theorem extremum : excursion a.budget = realV a.excursionZ := by
  funext i
  exact (value_add _ _).symm

theorem nonlinear_ok {a : Account} {p : Parameters} {c : Comparison.Chart}
    {h : Disc} {dt : ℂ} (e : p.Valid c) (u : h.Holds dt) (d : a.nonlinear p h = true) :
    ‖dt*c.scale‖ ≤ a.budget.u ∧
    ∀ i, c.bilCap (excursion a.budget) (excursion a.budget) i ≤ a.budget.q i := by
  simp only [nonlinear,decide_eq_true_eq] at d
  have pos : positiveV a.excursionZ := fun i => value_nonneg.mpr (d.2 i).1
  rw [norm_mul,a.extremum]
  exact ⟨(upward_mul (norm_nonneg _) (norm_nonneg _) u.upper e.scale.upper).trans
    (value_le.mpr d.1),fun i => (e.dual pos pos i).trans (value_le.mpr (d.2 i).2)⟩

end Account

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.action_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.product_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.rows_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.weight_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.tail_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.nest_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.intMatrix_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Account.validated
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.at_one
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.identity
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.coverage
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.diag_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.factor_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.conversion_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.division_cost
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.rounded
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.fee_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.excess_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.LinearData.certificate
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.lin
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.timed
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.upward_mul
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.capForm
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Parameters.Valid.dual
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Account.extremum
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Account.nonlinear_ok
```

### File `results/AASSeries.lean`

```lean
/-
Exact integer residual checks for the time polynomial of degree 15.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
A successful Panel.good check proves the analytic Certificate on all
complex parameters in a unit polydisc. Power series identities are exact,
including the affine tail and all high-degree bilinear terms.
-/
import AASMatrix

set_option format.width 180

/-! Product sums for the three nonlinear convolutions of each time coefficient. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def foldB (g : ℕ → Block) : ℕ → Block
  | 0 => nilB
  | n+1 => (foldB g n).add (g n)

def convB (x y : ℕ → Block) (n : ℕ) :=
  foldB (fun i => (x i).times (y (n-i))) (n+1)

noncomputable section
def conv (x y : ℕ → ℂ) (n : ℕ) := ∑ i ∈ Finset.range (n+1), x i*y (n-i)
def shifted (p s : ℂ) (x : ℕ → ℂ) (i : ℕ) := s*x i + (if i=0 then p else 0)

theorem fold_ok {g : ℕ → Block} {x : ℕ → ℂ} {z : CVec} {n : ℕ}
    (h : ∀ i < n, (g i).Gives z (x i)) :
    (foldB g n).Gives z (∑ i ∈ Finset.range n, x i) := by
  induction n with
  | zero =>
    rw [Finset.range_zero,Finset.sum_empty]
    exact nilB_valid z
  | succ n ih =>
    rw [foldB,Finset.sum_range_succ]
    exact (ih (fun i t => h i (by omega))).add (h n (by omega))

theorem conv_ok {g f : ℕ → Block} {x y : ℕ → ℂ} {z : CVec} {n : ℕ}
    (hz : z ∈ polydisc) (h : ∀ i ≤ n, (g i).Gives z (x i))
    (p : ∀ i ≤ n, (f i).Gives z (y i)) :
    (convB g f n).Gives z (conv x y n) :=
  fold_ok fun i t => (h i (by omega)).times (p (n-i) (Nat.sub_le _ _)) hz

theorem conv_comm (x y : ℕ → ℂ) (n : ℕ) : conv x y n = conv y x n := by
  rw [conv,conv,←Finset.sum_range_reflect]
  apply Finset.sum_congr rfl
  intro i hi
  have t := Finset.mem_range.mp hi
  rw [Nat.add_sub_cancel,Nat.sub_sub_self (by omega : i ≤ n),mul_comm]

theorem conv_shifted (p s : ℂ) (x y : ℕ → ℂ) (n : ℕ) :
    conv (shifted p s x) y n = s*conv x y n+p*y n := by
  simp [conv,shifted,add_mul,Finset.sum_add_distrib,Finset.mul_sum,mul_assoc,ite_mul]
end

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! An exact coefficient identity for the affine and quadratic parts in a single convolution. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

noncomputable section

def col (X : ℕ → CVec) (i : Fin 4) (n : ℕ) := X n i

def rhs (c : Comparison.Chart) (X : ℕ → CVec) (n : ℕ) : CVec :=
  let v := col X
  let p := conv (shifted c.p c.scale (v 0)) (fun l => c.form (X l)) n
  let q := conv (shifted c.v c.scale (v 3)) (v 0) n + c.p*v 3 n
  let r := conv (shifted c.q c.scale (v 2)) (v 1) n + c.q*v 2 n
  ![c.gain*v 0 n-p,c.g*q-r-c.d*v 1 n,c.e*(v 1 n-v 2 n),
    c.f*(v 1 n-v 3 n+(if n=0 then c.h else 0))]

variable (c : Comparison.Chart) (X : ℕ → CVec) (dt : ℂ) (n : ℕ)

theorem bil_zero :
    Comparison.diagonal (c.bilCoeff X dt 0) n =
      -(dt*c.scale)*conv (col X 0) (fun l => c.form (X l)) n := by
  simp only [Comparison.diagonal,Chart.bilCoeff,conv,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp [Chart.bil,col,mul_assoc]

theorem bil_one :
    Comparison.diagonal (c.bilCoeff X dt 1) n = dt*c.scale*(
      c.g*conv (col X 0) (col X 3) n-conv (col X 1) (col X 2) n) := by
  simp only [Comparison.diagonal,Chart.bilCoeff,conv,Finset.mul_sum,←Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  simp [Chart.bil,col,mul_assoc]

theorem rhs_coeff (i : Fin 4) :
    c.affCoeff X dt i n + Comparison.diagonal (c.bilCoeff X dt i) n = dt*rhs c X n i := by
  fin_cases i
  · change c.affCoeff X dt 0 n + Comparison.diagonal (c.bilCoeff X dt 0) n = dt*rhs c X n 0
    rw [bil_zero]
    simp [Chart.affCoeff,Chart.source,applyC,Chart.linear,Fin.sum_univ_succ,rhs,
      conv_shifted,col,Chart.form]
    ring
  · change c.affCoeff X dt 1 n + Comparison.diagonal (c.bilCoeff X dt 1) n = dt*rhs c X n 1
    rw [bil_one]
    have a := conv_comm (col X 3) (col X 0) n
    have b := conv_comm (col X 2) (col X 1) n
    simp [Chart.affCoeff,Chart.source,applyC,Chart.linear,Fin.sum_univ_succ,rhs,
      conv_shifted,a,b]
    simp only [col]
    ring
  · simp [Chart.affCoeff,Chart.source,applyC,Chart.linear,Fin.sum_univ_succ,rhs,
      Comparison.diagonal,Chart.bilCoeff,Chart.bil,col]
    exact Or.inl (by ring)
  · simp [Chart.affCoeff,Chart.source,applyC,Chart.linear,Fin.sum_univ_succ,rhs,
      Comparison.diagonal,Chart.bilCoeff,Chart.bil,col]
    split <;> ring

end

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Order-by-order evaluation of the physical coordinates and the shifted linear terms. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace System

def flat (a : System) (c : Comparison.Chart) :=
  a.centered = false → c.p = 0 ∧ c.q = 0 ∧ c.scale = 1

theorem flat_ok (C : Cell) (k : Kind) (big : Bool) (z : CVec) :
    (fromBox C k big).flat (config C k big z) := by
  intro t
  cases k
  · exact ⟨rfl,rfl,rfl⟩
  · cases t
  · cases t
  · exact ⟨rfl,rfl,rfl⟩

def rescaled (a : System) (x : Block) :=
  if a.centered then a.weight.times x else x

def level (a : System) (Y : ℕ → BVec) (i : Fin 4) (n : ℕ) :=
  (a.rescaled (Y n i)).add (if n=0 then a.center i else nilB)

def adjustment (a : System) (x : Block) (i : Fin 4) :=
  if a.centered then (a.center i).times x else nilB

def delta (a : System) (n : ℕ) := if n=0 then a.shiftB else nilB
def unitGain (a : System) (x : Block) := if a.centered then nilB else x

variable {a : System} {c : Comparison.Chart} {z : CVec} {Y : ℕ → BVec} {X : ℕ → CVec}
  {x : Block} {y : ℂ} (p : a.Valid z c) (hz : z ∈ polydisc) (f : a.flat c)
include p

theorem Valid.delta (n : ℕ) : (a.delta n).Gives z (if n=0 then c.h else 0) := by
  by_cases e : n = 0
  · simp only [System.delta,e,if_true]; exact p.shiftB
  · simp only [System.delta,e,if_false]; exact nilB_valid z

theorem Valid.unitGain (t : x.Gives z y) : (a.unitGain x).Gives z (c.gain*y) := by
  rw [p.gain,System.unitGain]
  cases a.centered <;> simp only [Bool.false_eq_true,if_false,if_true,zero_mul,one_mul]
  · exact t
  · exact nilB_valid z

include hz f
theorem Valid.rescaled (t : x.Gives z y) : (a.rescaled x).Gives z (c.scale*y) := by
  rw [System.rescaled]
  cases e : a.centered
  · rw [(f e).2.2,one_mul]; exact t
  · exact p.weight.times t hz

theorem Valid.level {n : ℕ} (e : agrees (Y n) z (X n)) (i : Fin 4) :
    (a.level Y i n).Gives z (shifted (![c.p,c.q,c.q,c.v] i) c.scale (col X i) n) := by
  have t := p.rescaled hz f (e i)
  by_cases w : n = 0
  · rw [System.level,shifted,if_pos w,if_pos w]
    exact t.add (p.center i)
  · rw [System.level,shifted,if_neg w,if_neg w]
    exact t.add (nilB_valid z)

theorem Valid.adjustment (t : x.Gives z y) (i : Fin 4)
    (w : i = 0 ∨ i = 1) : (a.adjustment x i).Gives z (![c.p,c.q,c.q,c.v] i*y) := by
  rw [System.adjustment]
  cases e : a.centered
  · have u : ![c.p,c.q,c.q,c.v] i = 0 := by
      rcases w with rfl|rfl
      · exact (f e).1
      · exact (f e).2.1
    rw [u,zero_mul]
    exact nilB_valid z
  · exact (p.center i).times t hz

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Coefficient computation for all four equations, in the order in which the interval products are accumulated. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace System

def coeff (a : System) (Y : ℕ → BVec) (n : ℕ) : BVec :=
  let t := Y n
  let p := convB (a.level Y 0) (fun l => sum (Y l)) n
  let q := (convB (a.level Y 3) (fun l => Y l 0) n).add (a.adjustment (t 3) 0)
  let r := (convB (a.level Y 2) (fun l => Y l 1) n).add (a.adjustment (t 2) 1)
  ![(a.unitGain (t 0)).sub p,((Block.scalar gD q).sub r).sub (Block.scalar dD (t 1)),
    Block.scalar eD ((t 1).sub (t 2)),Block.scalar fD (((t 1).sub (t 3)).add (a.delta n))]

variable {a : System} {c : Comparison.Chart} {z : CVec} {Y : ℕ → BVec} {X : ℕ → CVec}
  (p : a.Valid z c) (hz : z ∈ polydisc) (f : a.flat c)
include p hz f

theorem Valid.coeff (n : ℕ) (d : ∀ l ≤ n, agrees (Y l) z (X l)) :
    agrees (a.coeff Y n) z (rhs c X n) := by
  have t := d n le_rfl
  have w (i j : Fin 4) := conv_ok hz
    (fun l (h : l ≤ n) => p.level hz f (d l h) i) (fun l h => d l h j)
  intro i
  fin_cases i
  · exact (p.unitGain (t 0)).sub (conv_ok hz
      (fun l h => p.level hz f (d l h) 0) (fun l h => p.sum hz (d l h)))
  · have q := (w 3 0).add (p.adjustment hz f (t 3) 0 (Or.inl rfl))
    have r := (w 2 1).add (p.adjustment hz f (t 2) 1 (Or.inr rfl))
    exact ((q.scalar p.data.g hz).sub r).sub ((t 1).scalar p.data.d hz)
  · exact ((t 1).sub (t 2)).scalar p.data.e hz
  · exact (((t 1).sub (t 3)).add (p.delta n)).scalar p.data.f hz

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A model for each divided right hand side. Equality of the 70 center coefficients and its radius pay the exact defect. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

abbrev TVec := Four Terms
abbrev StateSeries := ℕ → TVec

def asBlocks (V : TVec) : BVec := fun i => Block.terms (V i)
noncomputable def polyValue (V : TVec) (z : CVec) : CVec := fun i => nominal (V i) z
def sample (V : TVec) := bounds (raw (asBlocks V))
def rangeTime (h : Terms) := (Block.terms h).out.enclosure

theorem poly_ok (V : TVec) (z : CVec) : agrees (asBlocks V) z (polyValue V z) :=
  fun i => Block.polynomial (V i)

theorem sample_ok {z : CVec} (hz : z ∈ polydisc) (V : TVec) :
    carries (sample V) (polyValue V z) :=
  box_bound (X:=raw (asBlocks V)) (fun i => (poly_ok V z i) rfl) hz

theorem rangeTime_ok {z : CVec} (hz : z ∈ polydisc) (h : Terms) :
    (rangeTime h).Holds (nominal h z) :=
  Grid.Model.Holds.disc (Block.polynomial _ rfl) (Grid.basis_unit hz) (Grid.base_weight _)

def increment (a : System) (X : StateSeries) (h : Terms) (l : ℕ) (i : Fin 4) :=
  ((Block.terms h).times (a.coeff (fun n => asBlocks (X n)) l i)).divide ((l+1:ℕ):ℤ)

def matchesTerms (p : Block) (r : Terms) := p.ok && decide (∀ j, p.out.a j = r j)
def correctTerms (a : System) (X : StateSeries) (h : Terms) :=
  decide (∀ l ∈ Finset.range 15, ∀ i, matchesTerms (increment a X h l i) (X (l+1) i) = true)
def charge (a : System) (X : StateSeries) (h : Terms) (l : ℕ) (i : Fin 4) :=
  ((l+1:ℕ):ℤ)*(increment a X h l i).out.r

theorem scaled_residual {x : ℂ} {n : ℕ} (p : 0 < n) {u : Block} {q : Terms} {z : CVec}
    (a : u.Gives z (x / ((n:ℤ):ℂ))) (h : matchesTerms u q = true) :
    ‖x - (n:ℂ)*nominal q z‖ ≤ value ((n:ℤ)*u.out.r) := by
  simp only [matchesTerms,Bool.and_eq_true,decide_eq_true_eq] at h
  have b : ‖x / ((n:ℤ):ℂ)-nominal u.out.a z‖ ≤ value u.out.r := a h.1
  rw [funext h.2,Int.cast_natCast] at b
  rw [nat_mul]
  have e := mul_le_mul_of_nonneg_left b (Nat.cast_nonneg (α:=ℝ) n)
  rw [←Complex.norm_natCast,←norm_mul,mul_sub,mul_div_cancel₀ _ (by exact_mod_cast p.ne' : (n:ℂ) ≠ 0),
    Complex.norm_natCast] at e
  exact e

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! All fifteen low-order terms and a uniform bound for the polynomial path on one step. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

noncomputable def values (X : StateSeries) (z : CVec) (n : ℕ) := polyValue (X n) z
def caps (x : DVec) : ZVec := fun i => (x i).cap
def sizes (X : StateSeries) (n : ℕ) := caps (sample (X n))
def lowCost (a : System) (X : StateSeries) (h : Terms) (i : Fin 4) :=
  ∑ l ∈ Finset.range 15, charge a X h l i
def pathCost (a : Account) (X : StateSeries) (i : Fin 4) :=
  a.head i + a.radius i + ∑ l ∈ Finset.range 16, sizes X l i

variable {X : StateSeries} {h : Terms} {z : CVec} {a : System} {c : Comparison.Chart}
  (hz : z ∈ polydisc)
include hz

theorem sizes_bound (X : StateSeries) (n : ℕ) (i : Fin 4) :
    ‖values X z n i‖ ≤ realV (sizes X n) i := (sample_ok hz (X n) i).upper

theorem pathCost_bound (b : Account) (X : StateSeries) (i : Fin 4) :
    Analytic.cost (values X z) b.budget i ≤ value (pathCost b X i) := by
  rw [Analytic.cost,pathCost,value_add,value_add,Grid.value_sum]
  exact add_le_add le_rfl (Finset.sum_le_sum fun l _ => sizes_bound hz X l i)

theorem lowCost_bound (p : a.Valid z c) (f : a.flat c) (d : correctTerms a X h = true)
    (i : Fin 4) :
    (∑ l ∈ Finset.range 15, ‖c.affCoeff (values X z) (nominal h z) i l +
      Comparison.diagonal (c.bilCoeff (values X z) (nominal h z) i) l -
      polyRate (values X z) i l‖) ≤ value (lowCost a X h i) := by
  simp only [correctTerms,decide_eq_true_eq] at d
  rw [lowCost,Grid.value_sum]
  apply Finset.sum_le_sum
  intro l hl
  have v := p.coeff (X:=values X z) (Y:=fun n => asBlocks (X n)) hz f l
    (fun n _ => poly_ok (X n) z) i
  have t := ((Block.polynomial h).times v hz).divide ((l+1:ℕ):ℤ) hz
  rw [rhs_coeff]
  exact scaled_residual (Nat.succ_pos _) t (d l hl i)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The full linear contribution of the last retained coefficient is charged to the residual. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def dominated (x : CVec) (r : ZVec) := ∀ i, ‖x i‖ ≤ value (r i)

theorem scalarCap {x y : ℂ} {a b : ℤ}
    (h : ‖x‖ ≤ value a) (k : ‖y‖ ≤ value b) : ‖x*y‖ ≤ value (up a b) := by
  rw [norm_mul]
  exact upward_mul (norm_nonneg _) (norm_nonneg _) h k

theorem plusCap {x y : ℂ} {a b : ℤ}
    (h : ‖x‖ ≤ value a) (k : ‖y‖ ≤ value b) : ‖x+y‖ ≤ value (a+b) :=
  (norm_add_le _ _).trans ((add_le_add h k).trans_eq (value_add a b).symm)

theorem minusCap {x y : ℂ} {a b : ℤ}
    (h : ‖x‖ ≤ value a) (k : ‖y‖ ≤ value b) : ‖x-y‖ ≤ value (a+b) :=
  (norm_sub_le _ _).trans ((add_le_add h k).trans_eq (value_add a b).symm)

theorem dominated.pos {x : CVec} {r : ZVec} (s : dominated x r) : positiveV r :=
  fun i => (norm_nonneg _).trans (s i)

def linearCost (p : Parameters) (centered : Bool) (x : ZVec) : ZVec :=
  let v := caps p.base
  ![if centered then up (v 0) (p.capForm x) else x 0,
    up p.g.cap (up (v 3) (x 0)+up (v 0) (x 3)) +
      up (p.d.cap+v 2) (x 1) + up (v 1) (x 2),
    up p.e.cap (x 1+x 2),up p.f.cap (x 1+x 3)]

noncomputable def lin (c : Comparison.Chart) (x : CVec) : CVec :=
  ![c.gain*x 0-c.p*c.form x,c.g*(c.v*x 0+c.p*x 3)-(c.d+c.q)*x 1-c.q*x 2,
    c.e*(x 1-x 2),c.f*(x 1-x 3)]

theorem lin_eq (c : Comparison.Chart) (x : CVec) (i : Fin 4) :
    applyC c.linear x i = lin c x i := by
  fin_cases i <;> simp [applyC,Chart.linear,Fin.sum_univ_succ,lin,Chart.form] <;> ring

theorem linearCost_ok {a : System} {z : CVec} {c : Comparison.Chart}
    {x : CVec} {r : ZVec} (h : a.Valid z c) (f : a.flat c) (p : dominated x r)
    (i : Fin 4) : ‖applyC c.linear x i‖ ≤ value (linearCost a.params a.centered r i) := by
  rw [lin_eq]
  have u := h.data
  have v := fun j => (u.base j).upper
  fin_cases i
  · change ‖c.gain*x 0-c.p*c.form x‖ ≤ value (if a.centered then _ else _)
    rw [h.gain]
    cases e : a.centered
    · simp only [Bool.false_eq_true,if_false,(f e).1,one_mul,zero_mul,sub_zero]
      exact p 0
    · simp only [if_true,zero_mul,zero_sub,norm_neg]
      exact scalarCap (v 0) ((c.form_bound (u:=realV r) p).trans (u.capForm p.pos))
  · exact minusCap (minusCap
      (scalarCap u.g.upper (plusCap (scalarCap (v 3) (p 0)) (scalarCap (v 0) (p 3))))
      (scalarCap (plusCap u.d.upper (v 2)) (p 1))) (scalarCap (v 1) (p 2))
  · exact scalarCap u.e.upper (minusCap (p 1) (p 2))
  · exact scalarCap u.f.upper (minusCap (p 1) (p 3))

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Triangular summation of high orders. One accumulated vector contains precisely the eligible second factors. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Grid (value_sum)

def accum (X : StateSeries) (r : ℕ) : ZVec :=
  fun i => ∑ s ∈ Finset.Ico (15-r) 16, sizes X s i

theorem sizes_dom {z : CVec} (hz : z ∈ polydisc) (X : StateSeries) (l : ℕ) :
    dominated (values X z l) (sizes X l) := sizes_bound hz X l

theorem accum_pos {z : CVec} (hz : z ∈ polydisc) (X : StateSeries) (r : ℕ) :
    positiveV (accum X r) := by
  intro i
  rw [realV,accum,value_sum]
  exact Finset.sum_nonneg fun s _ => (sizes_dom hz X s).pos i

theorem collect (c : Comparison.Chart) (X : StateSeries) (r : ℕ) (u : Vec) (i : Fin 4) :
    (∑ s ∈ Finset.Ico (15-r) 16, c.bilCap u (realV (sizes X s)) i) =
      c.bilCap u (realV (accum X r)) i := by
  fin_cases i <;>
    simp [Chart.bilCap,Chart.formCap,realV,accum,value_sum,mul_add,Finset.mul_sum,Finset.sum_add_distrib]

theorem sum_norm {z : CVec} (hz : z ∈ polydisc) (c : Comparison.Chart)
    (X : StateSeries) (r : ℕ) (i : Fin 4) :
    (∑ s ∈ Finset.Ico (15-r) 16, ‖c.bil (values X z r) (values X z s) i‖) ≤
      c.bilCap (realV (sizes X r)) (realV (accum X r)) i := by
  rw [←collect]
  exact Finset.sum_le_sum fun s _ => c.bil_bound (sizes_bound hz X r) (sizes_bound hz X s) i

def bill (X : StateSeries) (j k : Fin 4) :=
  ∑ r ∈ Finset.range 16, up (sizes X r j) (accum X r k)

theorem bill_ok (X : StateSeries) (j k : Fin 4) :
    (∑ r ∈ Finset.range 16, realV (sizes X r) j * realV (accum X r) k) ≤
    value (bill X j k) := by
  rw [bill,value_sum]
  exact Finset.sum_le_sum fun r _ => (up_bound _ _).1

def quadraticCost (p : Parameters) (X : StateSeries) : ZVec :=
  ![∑ r ∈ Finset.range 16, up (sizes X r 0) (p.capForm (accum X r)),
    up p.g.cap (bill X 0 3)+bill X 1 2,0,0]

theorem quadraticCost_ok {p : Parameters} {c : Comparison.Chart}
    {z : CVec} (hz : z ∈ polydisc) (h : p.Valid c) (X : StateSeries) (i : Fin 4) :
    (∑ r ∈ Finset.range 16, ∑ s ∈ Finset.Ico (15-r) 16,
       ‖c.bil (values X z r) (values X z s) i‖) ≤ value (quadraticCost p X i) := by
  apply (Finset.sum_le_sum (s:=Finset.range 16) fun r _ => sum_norm hz c X r i).trans
  fin_cases i
  · change _ ≤ value ( ∑ r ∈ Finset.range 16,
      up (sizes X r 0) (p.capForm (accum X r)))
    rw [value_sum]
    exact Finset.sum_le_sum fun r _ => h.dual (sizes_dom hz X r).pos (accum_pos hz X r) 0
  · change (∑ r ∈ Finset.range 16,
        (‖c.g‖*realV (sizes X r) 0*realV (accum X r) 3+
        realV (sizes X r) 1*realV (accum X r) 2)) ≤ value (_+_)
    simp only [Finset.sum_add_distrib,mul_assoc,←Finset.mul_sum,value_add]
    refine add_le_add (upward_mul (norm_nonneg _) ?_ h.g.upper (bill_ok X 0 3)) (bill_ok X 1 2)
    exact Finset.sum_nonneg fun r _ =>
      mul_nonneg ((sizes_dom hz X r).pos 0) (accum_pos hz X r 3)
  · simp [Chart.bilCap,quadraticCost]
  · simp [Chart.bilCap,quadraticCost]

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The final degree-fifteen residual inequality. Multiplication by the time bound occurs after collecting high terms. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def highCost (a : System) (X : StateSeries) (h : Terms) (i : Fin 4) :=
  up (rangeTime h).cap (linearCost a.params a.centered (sizes X 15) i +
      up a.params.scale.cap (quadraticCost a.params X i))

def paid (a : System) (X : StateSeries) (h : Terms) (b : Account) :=
  correctTerms a X h && decide (∀ i, lowCost a X h i + highCost a X h i ≤ b.defect i)

theorem tail_split (c : Comparison.Chart) (Y : ℕ → CVec) (dt : ℂ) (i : Fin 4) :
    highNorm 15 15 15 (c.bilCoeff Y dt i) + ‖c.affCoeff Y dt i 15‖ =
      ‖dt‖*(‖applyC c.linear (Y 15) i‖ +
      ‖c.scale‖*(∑ r ∈ Finset.range 16, ∑ s ∈ Finset.Ico (15-r) 16, ‖c.bil (Y r) (Y s) i‖)) := by
  simp only [highNorm,Chart.bilCoeff,Chart.affCoeff,show (15:ℕ) ≠ 0 by decide,if_false,
    zero_add,norm_mul,←Finset.mul_sum,mul_assoc]
  ring

variable {X : StateSeries} {h : Terms} {z : CVec} {a : System} {c : Comparison.Chart}
  (hz : z ∈ polydisc) (p : a.Valid z c) (f : a.flat c)
include hz p f

theorem highCost_bound (X : StateSeries) (h : Terms) (i : Fin 4) :
    highNorm 15 15 15 (c.bilCoeff (values X z) (nominal h z) i) +
      ‖c.affCoeff (values X z) (nominal h z) i 15‖ ≤ value (highCost a X h i) := by
  rw [tail_split,highCost]
  refine upward_mul (norm_nonneg _) (by positivity) (rangeTime_ok hz h).upper ?_
  rw [value_add]
  exact add_le_add (linearCost_ok p f (sizes_dom hz X 15) i)
    (upward_mul (norm_nonneg _) (by positivity) p.data.scale.upper (quadraticCost_ok hz p.data X i))

theorem defect_bound {b : Account} (d : paid a X h b = true) (i : Fin 4) :
    loss 15 15 15 (c.affCoeff (values X z) (nominal h z) i)
      (c.bilCoeff (values X z) (nominal h z) i) (polyRate (values X z) i) +
      ‖c.affCoeff (values X z) (nominal h z) i 15‖ ≤ b.budget.defect i := by
  simp only [paid,Bool.and_eq_true,decide_eq_true_eq] at d
  rw [loss,add_assoc]
  have e := value_le.mpr (d.2 i)
  rw [value_add] at e
  exact (add_le_add (lowCost_bound hz p f d.1 i) (highCost_bound hz p f X h i)).trans e

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A completely integer predicate implying the analytic certificate on one time step for every complex input. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure Panel where
  h : Terms
  X : StateSeries
  D : ℕ → ZMat
  a : Account

namespace Panel
variable (p : Panel)

def linear (s : System) : LinearData :=
  ⟨s.params.timed (fun n => sample (p.X n)) (rangeTime p.h),p.D⟩

def good (s : System) :=
  p.a.good && (p.linear s).certify p.a && paid s p.X p.h p.a &&
    p.a.nonlinear s.params (rangeTime p.h)

noncomputable def data (s : System) (c : Comparison.Chart) (z : CVec) :=
  (p.linear s).mat (c.jacCoeff (values p.X z) (nominal p.h z))

variable {p} {s : System} {c : Comparison.Chart} {z : CVec}

theorem certificate (d : p.good s = true) (hz : z ∈ polydisc)
    (q : s.Valid z c) (f : s.flat c) :
    Certificate c (nominal p.h z) (values p.X z) (p.data s c z) p.a.budget Grid.mesh := by
  simp only [good,Bool.and_eq_true] at d
  obtain ⟨⟨⟨a,m⟩,b⟩,n⟩ := d
  have t := rangeTime_ok hz p.h
  obtain ⟨u,v⟩ := Account.nonlinear_ok q.data t n
  have j : ∀ l ≤ 15, covers ((p.linear s).J l)
      (c.jacCoeff (values p.X z) (nominal p.h z) l) := by
    intro l _
    exact q.data.timed (X:=fun i => sample (p.X i)) (Y:=values p.X z) (l:=l)
      t (sample_ok hz (p.X l))
  have x := LinearData.certificate (X:=c.jacCoeff (values p.X z) (nominal p.h z)) m j
  exact ⟨Account.validated a,x,rfl,defect_bound (X:=p.X) (b:=p.a) (h:=p.h) hz q f b,u,v⟩

def maximum (p : Panel) := ∑ i, |pathCost p.a p.X i|

theorem positive (p : Panel) : 0 ≤ value p.maximum :=
  value_nonneg.mpr (Finset.sum_nonneg (f:=fun i => |pathCost p.a p.X i|) fun _ _ => abs_nonneg _)

theorem bounded (hz : z ∈ polydisc) (p : Panel) (i : Fin 4) :
    Analytic.cost (values p.X z) p.a.budget i ≤ value p.maximum := by
  apply (pathCost_bound hz p.a p.X i).trans
  apply value_le.mpr
  exact (le_abs_self _).trans (Finset.single_le_sum (f:=fun i => |pathCost p.a p.X i|)
    (fun _ _ => abs_nonneg _) (Finset.mem_univ _))

end Panel

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.fold_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.conv_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.conv_comm
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.conv_shifted
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.bil_zero
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.bil_one
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.rhs_coeff
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.flat_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.level
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.adjustment
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.Valid.coeff
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.poly_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sample_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.rangeTime_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.scaled_residual
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sizes_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.pathCost_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.lowCost_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.scalarCap
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.lin_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.linearCost_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.collect
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sum_norm
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.bill_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.quadraticCost_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.tail_split
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.highCost_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.defect_bound
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.certificate
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.positive
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.bounded
```

### File `results/AASRun.lean`

```lean
/-
Correlated errors and finite time-step data.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
A successful list of integer checks produces the exact Schedule for
the complex equation, including the path bounds required for analytic
dependence. The hypothesis on the collection now has only integer data.
-/
import AASSeries

set_option format.width 180

/-! Coordinate discs of zero radius are omitted. Removing them changes neither the permitted combinations nor their bound. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

abbrev Active (r : ZVec) := {i : Fin 4 // r i ≠ 0}
def activeBox (r : ZVec) (j : Active r) : ZVec :=
  fun i => if i = j.val then r i else 0
noncomputable def columns {ι : Type} (V : ι → ZVec) := fun j => realV (V j)

theorem thin (r : ZVec) (s : Fin 4 → ℂ) (i : Fin 4) :
    combination (Comparison.box (realV r)) s i =
    combination (columns (activeBox r)) (fun j => s j.val) i := by
  let f (j : Fin 4) := (Comparison.box (realV r) j i:ℂ)*s j
  have t := Fintype.sum_subtype_add_sum_subtype (fun j => r j ≠ 0) f
  have g : (∑ j : {i : Fin 4 // ¬ r i ≠ 0}, f j.val) = 0 := by
    refine Finset.sum_eq_zero fun j _ => ?_
    have h := not_not.mp j.property
    by_cases v : i = j.val
    · simp [f,Comparison.box,realV,v,h]
    · simp [f,Comparison.box,v]
  rw [g,add_zero] at t
  change (∑ j, f j) = _
  rw [←t,combination]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [f,Comparison.box,realV,columns,activeBox]
  split <;> simp

theorem box_thin {r : ZVec} {u : CVec} (v : hull (Comparison.box (realV r)) u) :
    hull (columns (activeBox r)) u := by
  obtain ⟨s,h,e⟩ := v
  exact ⟨fun j => s j.val,fun j => h j.val,fun i => (e i).trans (thin r s i)⟩

theorem sum_thin {ι : Type} [Fintype ι] {r : ZVec} {u : CVec} {V : ι → ZVec}
    (v : hull (Sum.elim (columns V) (Comparison.box (realV r))) u) :
    hull (columns (Sum.elim V (activeBox r))) u := by
  obtain ⟨s,h,e⟩ := v
  refine ⟨Sum.elim (fun j => s (.inl j)) (fun j => s (.inr j.val)),?_,?_⟩
  · intro j
    cases j with
    | inl j => exact h (.inl j)
    | inr j => exact h (.inr j.val)
  · intro i
    rw [e]
    simp only [combination,Fintype.sum_sum_type,Sum.elim_inl,Sum.elim_inr,columns]
    exact congrArg (fun z => combination (columns V) (fun j => s (.inl j)) i + z)
      (thin r (fun j => s (.inr j)) i)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A finite family of real error columns, with a vector of exact polynomial centers. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure Family where
  ι : Type
  [finite : Fintype ι]
  V : ι → ZVec
  x : TVec

attribute [instance] Family.finite

def coefficients (X : PMVec) : TVec := fun i => (X i).a
def radii (X : PMVec) : ZVec := fun i => (X i).r

namespace Family
variable (d : Family)

def initial (X : PMVec) : Family :=
  { ι := Active (radii X), V := activeBox (radii X), x := coefficients X }

def span : ZVec := fun i => ∑ j, |d.V j i|
noncomputable def points (z : CVec) := Comparison.region (polyValue d.x z) (columns d.V)

def fits (X : PMVec) :=
  decide (∀ i, d.span i ≤ (X i).r ∧ ∀ k, d.x i k = (X i).a k)

theorem span_eq (i : Fin 4) :
    value (d.span i) = Comparison.width (columns d.V) i := by
  simp only [span,Grid.value_sum,Grid.value_abs]
  rfl

theorem enter (X : PMVec) (z : CVec) : boxAt X z ⊆ (initial X).points z := by
  intro u e
  exact box_thin (r:=radii X) (box_hull (fun i => e i))

theorem leave {d : Family} {X : PMVec} (h : d.fits X = true) (z : CVec) :
    d.points z ⊆ boxAt X z := by
  simp only [fits,decide_eq_true_eq] at h
  intro u e i
  have g : ‖u i-nominal (d.x i) z‖ ≤ Comparison.width (columns d.V) i :=
    hull.width_bound e i
  rw [funext (h i).2,←span_eq] at g
  exact g.trans (value_le.mpr (h i).1)

end Family

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Carrying correlated columns through one polynomial matrix. Four ticks are charged per input column and coordinate. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

theorem sum_polys (X : StateSeries) (z : CVec) (S : Finset ℕ) :
    polyValue (∑ l ∈ S, X l) z = ∑ l ∈ S, values X z l := by
  induction S using Finset.induction_on with
  | empty =>
    funext i
    simp [polyValue,nominal,Grid.eval]
  | @insert l S fresh ih =>
    rw [Finset.sum_insert fresh,Finset.sum_insert fresh,←ih]
    funext i
    exact Grid.eval_add _ _ _

namespace Panel
variable (p : Panel) (d : Family)

def endMatrix : ZMat := fun i j => ∑ l ∈ Finset.range 13, p.D l i j
def out : ZVec := fun i => p.a.radius i+(Fintype.card d.ι:ℤ)*4
def image (j : d.ι) := action p.endMatrix (d.V j)
def carry : Family :=
  { ι := d.ι ⊕ Active (p.out d)
    V := Sum.elim (p.image d) (activeBox (p.out d))
    x := ∑ l ∈ Finset.range 16, p.X l }

def stepOK (s : System) := p.good s &&
  decide (∀ i, d.span i ≤ p.a.input i ∧ ∀ k, d.x i k = p.X 0 i k)

theorem at_one (s : System) (c : Comparison.Chart) (z : CVec) :
    (p.data s c z).endpoint = realM p.endMatrix := (p.linear s).at_one _

theorem roundoff (s : System) (c : Comparison.Chart) (z : CVec) (j : d.ι) (i : Fin 4) :
    ∃ r : Fin 4 → ℝ, (∀ k,
      |(p.data s c z).endpoint i k * columns d.V j k-r k| ≤ Grid.mesh) ∧
        columns (p.image d) j i = ∑ k, r k := by
  rw [p.at_one]
  exact ⟨fun k => value (up (p.endMatrix i k) (d.V j k)),
    fun k => (up_bound _ _).err,Grid.value_sum Finset.univ (fun k => up (p.endMatrix i k) (d.V j k))⟩

theorem overhead (i : Fin 4) :
    p.a.budget.radius i + Fintype.card d.ι*(4*Grid.mesh) ≤ realV (p.out d) i := by
  have t := nat_ticks 4
  norm_num at t
  rw [realV,out,value_add,nat_mul,t]
  exact le_rfl

theorem next (z : CVec) :
    Comparison.region (∑ l ∈ Finset.range 16,values p.X z l)
      (Sum.elim (columns (p.image d)) (Comparison.box (realV (p.out d)))) ⊆
        (p.carry d).points z := by
  rw [←sum_polys]
  intro y u
  exact sum_thin u

end Panel

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A checked step gives the set enclosure on every parameter, using the same generators at the start and the end. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

namespace Panel
variable {p : Panel} {d : Family} {s : System} {z : CVec} {c : Comparison.Chart}
  (h : p.stepOK d s = true)
include h

theorem agree : d.x = p.X 0 := by
  simp only [stepOK,Bool.and_eq_true,decide_eq_true_eq] at h
  exact funext fun i => funext (h.2 i).2

theorem span_input (i : Fin 4) :
    Comparison.width (columns d.V) i ≤ p.a.budget.input i := by
  simp only [stepOK,Bool.and_eq_true,decide_eq_true_eq] at h
  rw [←d.span_eq]
  exact value_le.mpr (h.2 i).1

theorem verified (hz : z ∈ polydisc) (q : s.Valid z c) (f : s.flat c)
    {A B : Set CVec} (a : A ⊆ d.points z) (b : (p.carry d).points z ⊆ B) :
    StepProof c (nominal p.h z) A B (value p.maximum) := by
  have x := certificate ((Bool.and_eq_true _ _).mp h).1 hz q f
  refine ⟨d.ι,d.finite,columns d.V,columns (p.image d),realV (p.out d),
    values p.X z,p.data s c z,p.a.budget,Grid.mesh,x,bounded hz p,span_input h,
    p.roundoff d s c z,p.overhead d,?_,Subset.trans (p.next d z) b⟩
  rw [Family.points,agree h] at a
  exact a

end Panel

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The finite verification of a proposed sequence. The last increment may have either sign. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def run (s : System) (X : PMVec) : List Panel → Family × Bool
  | [] => (Family.initial X,true)
  | p :: t =>
    let q := run s X t
    (p.carry q.1,q.2 && p.stepOK q.1 s)

def complete (s : System) (X Y : PMVec) (ps : List Panel) :=
  !ps.isEmpty && (run s X ps).2 && (run s X ps).1.fits Y

variable {s : System} {X Y : PMVec} {ps : List Panel} {c : CVec → Comparison.Chart}
  (q : ∀ z ∈ polydisc, s.Valid z (c z)) (f : ∀ z, s.flat (c z))
include q f

theorem reached (h : (run s X ps).2 = true) :
    ∃ B, Schedule c (boxAt X) ((ps.map Panel.h).map nominal) B ∧
      ∀ z, B z ⊆ (run s X ps).1.points z := by
  induction ps with
  | nil => exact ⟨boxAt X,.start,Family.enter X⟩
  | cons p t ih =>
    simp only [run,Bool.and_eq_true] at h
    obtain ⟨B,hB,e⟩ := ih h.1
    refine ⟨(p.carry (run s X t).1).points,?_,fun _ => Subset.rfl⟩
    rw [List.map_cons,List.map_cons]
    exact .advance hB (nominal_expr p.h) (Panel.positive p) (fun z hz =>
      Panel.verified h.2 hz (q z hz) (f z) (e z) Subset.rfl)

theorem chain (h : complete s X Y ps = true) :
    Schedule c (boxAt X) ((ps.map Panel.h).map nominal) (boxAt Y) := by
  cases ps with
  | nil => simp [complete] at h
  | cons p t =>
    simp only [complete,run,Bool.and_eq_true] at h
    obtain ⟨B,hB,e⟩ := reached q f h.1.2.1
    rw [List.map_cons,List.map_cons]
    exact .advance hB (nominal_expr p.h) (Panel.positive p) (fun z hz =>
      Panel.verified h.1.2.2 hz (q z hz) (f z) (e z) (Family.leave h.2 z))

omit q f in
def IntegerRun (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  ∃ ps : List Panel, t.ts = ps.map Panel.h ∧
    complete (System.fromBox C k big) (raw (first C k big)) t.X ps = true

omit q f in
theorem sound : Sound IntegerRun := by
  intro t C k big test data
  obtain ⟨ps,e,u⟩ := data
  rw [Trip.Routed,e]
  exact chain (fun _ hz => System.correct test.check hz) (System.flat_ok C k big) u

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_integers (d : Checks.Ledger Checks.IntegerRun Data.exports) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_ledger Checks.sound d
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.wide_of_integers
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.thin
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.box_thin
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sum_thin
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Family.span_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Family.enter
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Family.leave
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sum_polys
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.roundoff
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.overhead
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.next
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.agree
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.span_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Panel.verified
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.reached
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.chain
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.sound
```

### File `results/AASReplay.lean`

```lean
/-
A Boolean test for any family of proposed certificates.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The return theorem now has one Boolean hypothesis. All proof obligations
other than the computation itself have been discharged.
-/
import AASRun

set_option format.width 180

/-! Computing the clock by integer addition. The tests on its partial sums include the final, signed step. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

def clockRun : List Terms → Terms × Bool
  | [] => (0,true)
  | p :: t =>
    let v := clockRun t
    let x := v.1+p
    (x,v.2 && decide ((Grid.Model.mk x 0).enclosure.r < x 0))

theorem ticks_ok {ts : List Terms} (d : (clockRun ts).2 = true) :
    Ticks ts (clockRun ts).1 := by
  induction ts with
  | nil => exact .start
  | cons p t ih =>
    simp only [clockRun,Bool.and_eq_true,decide_eq_true_eq] at d
    exact .next (ih d.1) d.2

def Family.endBox (d : Family) : PMVec := fun i => ⟨d.x i,d.span i⟩

theorem Family.endFits (d : Family) : d.fits d.endBox = true :=
  decide_eq_true (fun _ => ⟨le_rfl,fun _ => rfl⟩)

def equalPM (x y : PM) := decide (x.r = y.r ∧ ∀ i, x.a i = y.a i)
def compareOutputs (x y : Output) := decide (∀ i, i ≠ 0 → equalPM (x.get i) (y.get i) = true)

theorem samePM {x y : PM} (t : equalPM x y = true) : x = y := by
  simp only [equalPM,decide_eq_true_eq] at t
  cases x
  cases y
  exact congrArg₂ Grid.Model.mk (funext t.2) t.1

theorem compareOK {x y : Output} (t : compareOutputs x y = true) :
    ∀ i, i ≠ 0 → x.get i = y.get i := by
  simp only [compareOutputs,decide_eq_true_eq] at t
  exact fun i n => samePM (t i n)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Finite tests for one record. The time and state at the end of the last step are computed from the proposed polynomials. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

structure Proposal where
  ps : List Panel
  r : ℤ
  w : ZVec
  guardW : ZVec

namespace Proposal
variable (v : Proposal)

def stop (C : Cell) (k : Kind) (big : Bool) :=
  run (System.fromBox C k big) (raw (first C k big)) v.ps

def trip (C : Cell) (k : Kind) (big : Bool) : Trip :=
  let ts := v.ps.map Panel.h
  ⟨ts,⟨(clockRun ts).1,v.r⟩,(v.stop C k big).1.endBox,v.w⟩

def works (C : Cell) (k : Kind) (big : Bool) :=
  let t := v.trip C k big
  interior C && System.check C k big && allOK (first C k big) &&
    (clockRun t.ts).2 && decide (0 < t.T.enclosure.c - t.T.enclosure.r) &&
    (System.fromBox C k big).ready t.X && (t.amp C k big).correction t.T.r &&
    allOK (t.out C k big) && !v.ps.isEmpty && (v.stop C k big).2

def delivers (C : Cell) (k : Kind) (u : Envelope) :=
  v.works C k false && inside u (reading ((v.trip C k false).out C k false))

def enters (C : Cell) (k : Kind) (T : List Envelope) :=
  T.any fun u => starts u C && v.delivers C k u

def verifies (d : Record) (f : Bool) :=
  let C := d.cell
  let k := peakKind f
  let t := v.trip C k true
  let s := System.fromBox C k true
  v.works C k true && domainTest C f t.T.r t.X t.w && equalPM t.T d.time &&
    compareOutputs (reading (t.out C k true)) d.out && s.ready t.last &&
    (s.terminal t.last v.guardW).guard (Grid.larger Grid.scale 500)

variable {v} {C : Cell} {k : Kind} {big : Bool}

theorem correct (p : v.works C k big = true) :
    (v.trip C k big).Tests C k big ∧ IntegerRun (v.trip C k big) C k big := by
  simp only [works,Bool.and_eq_true,decide_eq_true_eq] at p
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨a,b⟩,c⟩,d⟩,e⟩,f⟩,g⟩,h⟩,l⟩,u⟩ := p
  refine ⟨⟨a,b,c,ticks_ok d,e,f,g,h⟩,v.ps,rfl,?_⟩
  simp only [complete,Bool.and_eq_true]
  exact ⟨⟨l,u⟩,Family.endFits _⟩

theorem delivers_ok {u : Envelope} (p : v.delivers C k u = true) :
    Sent IntegerRun C k u := by
  obtain ⟨t,h⟩ := (Bool.and_eq_true _ _).mp p
  exact ⟨v.trip C k false,(correct t).1,(correct t).2,h⟩

theorem enters_ok {T : List Envelope} (p : v.enters C k T = true) :
    Enter IntegerRun C k T := by
  obtain ⟨u,h,s⟩ := List.any_eq_true.mp p
  obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp s
  exact ⟨u,h,a,delivers_ok b⟩

theorem verifies_ok {d : Record} {f : Bool} (p : v.verifies d f = true) :
    InnerRun IntegerRun d := by
  simp only [verifies,Bool.and_eq_true] at p
  obtain ⟨⟨⟨⟨⟨w,m⟩,t⟩,e⟩,r⟩,g⟩ := p
  exact ⟨v.trip d.cell (peakKind f) true,f,(correct w).1,(correct w).2,
    ⟨m,samePM t,compareOK e,r,_,_,g⟩⟩

end Proposal

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Final checking program for any provider of integer proposals. It traverses the actual finite trees, in full. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc up up_bound value_add value_le value_lt value_nonneg value_pos)

open Plans

abbrev Provider := Cell → Kind → Bool → Proposal

def small (C : Cell) :=
  decide (100*C.amp.l < 35*baseS ∨ 100*(C.amp.l+C.amp.h) < 112*baseS)

def send (G : Provider) (u : Envelope) (C : Cell) :=
  let k := peakKind (small C)
  (G C k false).delivers C k u

def inspect (G : Provider) (j : Job) := j.plan.every (send G (transferLimit j)) j.root
def inspectRow (G : Provider) (r : Row) :=
  (below r).every (send G (belowLimit r)) (rootAt r (lowStrip r)) &&
    (above r).every (send G (aboveLimit r)) (rootAt r (highStrip r))

def inspectCore (G : Provider) (d : Record) :=
  let f := small d.cell
  (G d.cell (peakKind f) true).verifies d f

def checkAll (G : Provider) (t : Collection) :=
  trough.every (fun C => (G C .minimum false).enters C .minimum minima) troughRoot &&
    upward.every (fun C => (G C .up false).enters C .up upwardLimits) upwardRoot &&
    jobs.all (inspect G) && rows.all (inspectRow G) &&
    t.all (fun d => d.2.all (inspectCore G))

theorem checked {G : Provider} {t : Collection} (p : checkAll G t = true) :
    Ledger IntegerRun t := by
  simp only [checkAll,Bool.and_eq_true] at p
  obtain ⟨⟨⟨⟨mi,upwardData⟩,moves⟩,outer⟩,inner⟩ := p
  refine ⟨fun C v => Proposal.enters_ok (Tree.each mi v),
    fun C v => Proposal.enters_ok (Tree.each upwardData v),?_,?_,?_,?_⟩
  · intro j hj C m
    exact ⟨small C,Proposal.delivers_ok (Tree.each (List.all_eq_true.mp moves j hj) m)⟩
  · intro r hr C m
    have d := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp outer r hr)
    exact ⟨small C,Proposal.delivers_ok (Tree.each d.1 m)⟩
  · intro r hr C m
    have d := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp outer r hr)
    exact ⟨small C,Proposal.delivers_ok (Tree.each d.2 m)⟩
  · intro d u x e
    exact Proposal.verifies_ok (List.all_eq_true.mp (List.all_eq_true.mp inner d u) x e)

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_boolean {g : Checks.Provider} (d : Checks.checkAll g Data.exports = true) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_integers (Checks.checked d)
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.wide_of_boolean
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.ticks_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Family.endFits
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.samePM
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.compareOK
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Proposal.correct
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Proposal.delivers_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Proposal.enters_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Proposal.verifies_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.checked
```

### File `results/AASCalculation.lean`

```lean
/-
Fully specified finite predicate for the whole calculation.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The only hypothesis of the final result is that a particular closed Boolean
is true. The matching numerical program was run outside the kernel.
This is a conditional theorem. The C++ replay and its correspondence to
these definitions require independent review.
-/
import AASReplay

set_option format.width 180

/-! Integer proposal generation. All choices are checked separately by checkAll. A tabulated function has the original values. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks.Build
open Grid (Disc scale larger smaller up down quotient ratioUp)

def tab {n : ℕ} {α : Type} (f : Fin n → α) : Fin n → α :=
  let v := Array.ofFn f
  fun i => v[i.val]'(by simp [v])

theorem tab_eq {n : ℕ} {α : Type} (f : Fin n → α) : tab f = f := by
  funext i
  simp [tab]

def vec (x : TVec) : TVec := tab fun i => tab (x i)
def mat (x : ZMat) : ZMat := tab fun i => tab (x i)
def dMat (x : DMat) : DMat := tab fun i => tab (x i)
def entry (p : PM) : PM := ⟨tab p.a,p.r⟩
def cache (x : PMVec) : PMVec := tab (fun i => entry (x i))
def stage (x : Block) : Block := ⟨entry x.out,x.ok⟩
def freeze (a : System) : System :=
  ⟨tab (fun i => stage (a.center i)),stage a.weight,stage a.shiftB,a.centered⟩

theorem freeze_eq (a : System) : freeze a = a := by
  simp only [freeze,stage,entry,tab_eq]

def series (a : System) (x : TVec) (h : Terms) : ℕ → StateSeries
  | 0 => fun _ => x
  | n+1 =>
    let X := series a x h n
    let u := vec (fun i => (increment a X h n i).out.a)
    fun l => if l = n+1 then u else X l

def jac (a : System) (X : StateSeries) (h : Terms) : ℕ → DMat :=
  let g := a.params.timed (fun n => sample (X n)) (rangeTime h)
  let t := tab (fun i : Fin 16 => dMat (g i.val))
  fun l => t ⟨l%16,Nat.mod_lt _ (by decide)⟩

def identity : ZMat := fun i j => if i = j then scale else 0
def fundamental (J : ℕ → DMat) : ℕ → ℕ → ZMat
  | 0 => fun _ => identity
  | n+1 =>
    let D := fundamental J n
    let F : LinearData := ⟨J,D⟩
    let u := mat (fun i j => smaller (F.summed i j n) ((n+1:ℕ):ℤ))
    fun l => if l = n+1 then u else D l

end Checks.Build
end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Candidate selection for the linear and nonlinear comparison. Only the test on the final iterate is used by the theorem. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks.Build
open Grid (Disc scale larger smaller up down quotient ratioUp)

def integrate (C : ZMat) : ℕ → ZMat
  | 0 => fun _ _ => tailTick
  | n+1 =>
    let v := ∑ l ∈ Finset.range 19, weightTick l (15-n)
    let M := integrate C n
    mat (fun i j => (if i = j then v else 0)+product C M i j)

theorem integrate_eq (C : ZMat) (n : ℕ) : integrate C n = nest C n := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [integrate,mat,tab_eq,ih,nest]

def comparison (F : LinearData) : ZMat := mat fun i j =>
  if i = j then max 0 (F.diag i+F.sigma i i+scale) else F.off i j+F.sigma i j

def norm (F : LinearData) : ZMat := mat fun i j =>
  ((Finset.range 13).sup (fun l => (F.charge i j l).toNat) : ℕ)

def residual (F : LinearData) : ZMat := mat fun i j => LinearData.fee+F.excess i j

def search (p : Parameters) (H : ZMat) (head linear : ZVec) (u : ℤ) :
    ℕ → ZVec → ZVec × ZVec × ZVec
  | 0,r => (r,r,0)
  | n+1,r =>
    let outer := tab fun i => r i+larger (r i) 100+1
    let x := tab fun i => head i + outer i
    let q := tab (p.dual x x)
    let y := tab fun i => linear i+up u (action H q i)
    if ∀ i, y i < outer i then (outer,y,q)
    else search p H head linear u n y

def account (s : System) (X : StateSeries) (h : Terms) (F : LinearData) (b : ZVec) : Account :=
  let p := s.params
  let C := comparison F
  let P := norm F
  let L := residual F
  let R := mat F.sigma
  let H := integrate C 16
  let defect := tab fun i => lowCost s X h i + highCost s X h i
  let head := tab (action P b)
  let force := tab fun i => defect i + action L b i + action R head i
  let u := up (rangeTime h).cap p.scale.cap
  let linear := tab (action H force)
  let (outer,radius,q) := search p H head linear u 16 linear
  ⟨C,P,L,R,b,head,defect,force,q,u,outer,radius⟩

def panel (s : System) (d : Family) (h : Terms) : Panel :=
  let X := series s (vec d.x) h 15
  let J := jac s X h
  let D := fundamental J 12
  ⟨h,X,D,account s X h ⟨J,D⟩ (tab d.span)⟩

end Checks.Build
end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Proposed displacement velocities, clock radius, and slope interval. Failure to find a suitable value is never accepted on its own. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks.Build
open Grid (Disc scale larger smaller up down quotient ratioUp)

def enlarge (x : ℤ) := x + larger x 50 + 1

def velocities (p : Parameters) (x v : DVec) (r : ℤ) : ℕ → ZVec → ZVec
  | 0,w => w
  | n+1,w =>
    let cost := tab (accBound p x r w)
    let d := tab (fun i => (v i).cap+up r (cost i))
    if ∀ i, d i < w i then w
    else velocities p x v r n (tab (fun i => if d i < w i then w i else enlarge (d i)))

def tube (a : Amplitude) (r : ℤ) : Amplitude :=
  { a with w := velocities a.p a.x a.v r 32 (tab (fun i => enlarge (a.v i).cap)) }

def locate (a : Amplitude) : ℕ → ℤ → ℤ × ZVec
  | 0,_ => (0,0)
  | n+1,m =>
    let r := m+larger m 25+1
    let x := tube a r
    let den := x.margin r
    if (x.v 1).cap < down den r then (r,x.w)
    else locate a n (max m (ratioUp (x.v 1).cap den))

def finish (s : System) (big : Bool) (ps : List Panel) (d : Family) : Proposal :=
  let X := cache d.endBox
  let a := s.terminal X 0
  let q := locate a 10 (ratioUp (a.v 1).cap (steep a.s))
  let w := if big then (tube (s.terminal (bump X q.1 q.2) 0) (larger scale 500)).w else 0
  ⟨ps,q.1,q.2,w⟩

def advance (s : System) (old : List Panel × Family) (h : Terms) :=
  let p := panel s old.2 h
  (p::old.1,p.carry old.2)

def fromSteps (C : Cell) (k : Kind) (big : Bool) (ts : List Terms) : Proposal :=
  let s := freeze (System.fromBox C k big)
  let d := Family.initial (cache (raw (first C k big)))
  let q := ts.foldl (advance s) ([],d)
  finish s big q.1 q.2

theorem finish_panels (s : System) (big : Bool) (ps : List Panel) (d : Family) :
    (finish s big ps d).ps = ps := rfl

end Checks.Build
end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Fixed-point prediction of a time. This approximation contributes no enclosure to the proof. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks.Build
open Grid (Disc scale larger smaller up down quotient ratioUp)

def heights (X : TVec) : ZVec := tab (fun i => X i 0)
def base (s : System) (i : Fin 4) := (s.center i).out.a 0
def factor (s : System) := s.weight.out.a 0
def source (s : System) := s.shiftB.out.a 0
def formZ (v : ZVec) := v 0 + down kD.c (v 1) + v 2 + down mD.c (v 3)
def prodZ (x y : ℕ → ℤ) (j : ℕ) := ∑ r ∈ Finset.range (j+1), down (x r) (y (j-r))

def roughRhs (s : System) (x : ℕ → ZVec) (j : ℕ) : ZVec :=
  let v := x j
  let c := base s
  let u := factor s
  let l := fun n => formZ (x n)
  let a := prodZ (fun n => x n 0) l j
  let b := prodZ (fun n => x n 0) (fun n => x n 3) j
  let h := prodZ (fun n => x n 1) (fun n => x n 2) j
  ![(if s.centered then 0 else v 0) - down (c 0) (l j) - down u a,
    down gD.c (down (c 3) (v 0)+down (c 0) (v 3)+down u b)
       -down (dD.c+c 2) (v 1)-down (c 1) (v 2)-down u h,
    down eD.c (v 1-v 2),down fD.c (v 1-v 3+(if j=0 then source s else 0))]

def roughTerms (s : System) (v : ZVec) (h : ℤ) : ℕ → ℕ → ZVec
  | 0 => fun _ => v
  | j+1 =>
    let x := roughTerms s v h j
    let r := roughRhs s x j
    let w := tab (fun i => Int.tdiv (down h (r i)) ((j+1:ℕ):ℤ))
    fun n => if n=j+1 then w else x n

def roughStep (s : System) (v : ZVec) (h : ℤ) : ZVec :=
  let x := roughTerms s v h 15
  tab (fun i => ∑ n ∈ Finset.range 16, x n i)

def direct (s : System) (x : ZVec) : ZVec :=
  let p := fun i => base s i + down (factor s) (x i)
  tab ![(if s.centered then 0 else x 0)-down (p 0) (formZ x),
    down gD.c (down (p 3) (x 0)+down (base s 0) (x 3)) -
      down (dD.c+p 2) (x 1) - down (base s 1) (x 2),
    down eD.c (x 1-x 2),down fD.c (x 1-x 3+source s)]

def step : ℤ := 3*scale/40

def refineTime (s : System) (x : ZVec) (w : ℤ) : ℕ → ℤ
  | 0 => w
  | n+1 =>
    let r := refineTime s x w n
    let y := roughStep s x r
    let dx := direct s y
    let J := s.params.jac (fun i => ⟨y i,0⟩)
    let v := ∑ k, down (dx k) (J 1 k).c
    r + quotient (dx 1) (-v)

def locateTime (s : System) (peak : Bool) (level : ℤ) :
    ℕ → ℕ → ZVec → ℤ → ℤ
  | 0,_,_,_ => 0
  | left+1,i,x,m =>
    let y := roughStep s x step
    let n := direct s y 1
    let t := (i:ℤ)*step
    let threshold := if peak then 16*scale/5 else scale/4
    if t > threshold ∧ 0 < m ∧ n ≤ 0 ∧ (peak = true ∨ level < y 1) then
      t + refineTime s x (down step (quotient m (m-n))) 5
    else locateTime s peak level left (i+1) y n

def isPeak : Kind → Bool
  | .plain | .scaled => true
  | .minimum | .up => false

def predict (s : System) (X : TVec) (k : Kind) (q : ℤ) :=
  let x := heights X
  locateTime s (isPeak k) (if s.centered then 0 else q) 240 0 x (direct s x 1)

theorem rough_start (s : System) (v : ZVec) (h : ℤ) (n : ℕ) :
    roughTerms s v h n 0 = v := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [roughTerms]
    simp only [Ne.symm (Nat.succ_ne_zero n),if_false]
    exact ih

end Checks.Build
end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Time refocusing and the last polynomial time correction. The checker accepts only after independently bounding every resulting step. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks.Build
open Grid (Disc scale larger smaller up down quotient ratioUp)

def constant (n : ℤ) : Terms := fun j => if j = 0 then n else 0
def gain (k : Kind) (b z : ℤ) :=
  if isPeak k = true ∧ 955*scale/1000 ≤ b ∧ scale ≤ z ∧
        (985*scale/1000 ≤ b ∨ 2*scale ≤ z) then
    min scale ((32*scale+14*z)/100)
  else 0

def refocus (s : System) (X : TVec) (dt a : ℤ) : Terms :=
  if a = 0 then constant dt else
    let x := heights X
    let h := direct s x
    let w := tab (fun i =>
      let mag := max (scale/1000) (base s i+down (factor s) (x i))
      quotient (h i) (down mag mag))
    let rate := ∑ i, down (w i) (h i)
    tab fun j : Index => if j = 0 then dt else if j.val ≤ 7 then
      -down (down a dt) (quotient (∑ i, down (w i) (X i j)) rate) else 0

def prediction (Y : StateSeries) (step : Block) : ℕ → Block
  | 0 => nilB
  | j+1 =>
    let n := 5-j
    let item := Block.scalar (Disc.rational n 1) (Block.terms (Y n 1))
    stage (item.add (step.times (prediction Y step j)))

def improve (Y : StateSeries) (a : Disc) : ℕ → Terms
  | 0 => 0
  | n+1 =>
    let q := Block.terms (improve Y a n)
    tab (q.add (Block.scalar a (prediction Y q 5))).out.a

def shiftTime (s : System) (X : TVec) : Terms :=
  let Y := series s (vec X) (constant scale) 5
  improve Y ⟨quotient scale (-2*Y 2 1 0),0⟩ 5

def evolve (s : System) (dt a : ℤ) (d : Family) : ℕ → List Panel × Family
  | 0 => ([],d)
  | j+1 =>
    let q := evolve s dt a d j
    advance s q (refocus s q.2.x dt a)

def generate (C : Cell) (k : Kind) (big : Bool) : Proposal :=
  let s := freeze (System.fromBox C k big)
  let d := Family.initial (cache (raw (first C k big)))
  let b := inputs big C 0
  let z := inputs big C 1
  let T := predict s d.x k ((eqQ b).out.a 0)
  let n := (larger (12*T) scale).toNat
  let a := gain k (b.out.a 0) (z.out.a 0)
  let q := evolve s (T/n) a d n
  let r := advance s q (shiftTime s q.2.x)
  finish s big r.1 r.2

theorem fixed_time (s : System) (X : TVec) (dt : ℤ) :
    refocus s X dt 0 = constant dt := by
  rw [refocus,if_pos rfl]

theorem clock_center (s : System) (X : TVec) (dt a : ℤ) :
    refocus s X dt a 0 = dt := by
  rw [refocus]
  split
  · rfl
  · simp only [tab_eq,if_true]

end Checks.Build
end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak.Exclusion.FinalCheck

/-- A closed Boolean with no inputs. Evaluation of this test is external. -/
def calculation : Bool := Checks.checkAll Checks.Build.generate Data.exports

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
theorem wide_of_calculation (d : calculation = true) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_boolean (g:=Checks.Build.generate) d
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.calculation
#print axioms AGlob.Basin.Peak.wide_of_calculation
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.tab_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.freeze_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.integrate_eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.finish_panels
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.rough_start
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.fixed_time
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Build.clock_center
```

### File `results/AASFast.lean`

```lean
/-
Alternative evaluation of the same integer calculation.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
Memoized arrays, finite convolution sums and multisets implement the
original definitions. Equality of the two Booleans is proved in Lean
for every collection. Evaluating either Boolean is a separate task.
-/
import AASCalculation

set_option format.width 180

/-! Reusable coefficient arrays and the sparse polynomial convolution. The executable definitions come with pointwise equality proofs. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

structure Saved (α : Type) where
  get : α
  /-- Count of entries in the saved prefix. A separate data field keeps Lean from unboxing a saved closure. -/
  count : ℕ

def storeVec {n : ℕ} {α : Type} (f : Fin n → α) : Saved (Fin n → α) :=
  let v := Array.ofFn f
  ⟨fun i => v[i.val]'(by simp [v]),n⟩

theorem stored {n : ℕ} {α : Type} (f : Fin n → α) : (storeVec f).get = f := by
  funext i
  simp [storeVec]

def storeMat {n m : ℕ} {α : Type} (f : Fin n → Fin m → α) :
    Saved (Fin n → Fin m → α) :=
  let v := storeVec fun i => storeVec (f i)
  ⟨fun i j => (v.get i).get j,n⟩

theorem storedMat {n m : ℕ} {α : Type} (f : Fin n → Fin m → α) :
    (storeMat f).get = f := by simp only [storeMat,stored]

namespace Fast

def buckets : Saved (Index → Finset (Index × Index)) :=
  storeVec fun u => Finset.univ.filter fun ij =>
    Grid.degree ij.1 + Grid.degree ij.2 ≤ 4 ∧ Grid.join ij.1 ij.2 = u

def dot (p q : Terms) (u : Index) :=
  ∑ ij ∈ buckets.get u, p ij.1 * q ij.2

theorem dot_ok (p q : Terms) (u : Index) :
    dot p q u = Grid.bin Grid.degree Grid.join p q u := by
  simp only [dot,buckets,stored,Finset.sum_filter,Fintype.sum_prod_type,Grid.bin]

def convolution (p q : Terms) (k l : ℕ) : Saved Terms :=
  let a := storeVec (Grid.packed p k)
  let b := storeVec (Grid.packed q l)
  let d := (2:ℤ)^(80-k-l)
  storeVec fun j => dot a.get b.get j / d

theorem convolution_ok (p q : Terms) (k l : ℕ) :
    (convolution p q k l).get = Grid.conv Grid.degree Grid.join p q k l := by
  funext i
  simp only [convolution,stored,dot_ok,Grid.conv]

def mult (p q : PM) (k l : ℕ) : PM :=
  let a := Grid.mass p.a
  let b := Grid.mass q.a
  ⟨(convolution p.a q.a k l).get,70 + up p.r (b+q.r) + up a q.r +
    up (Grid.lost p.a k) b + up a (Grid.lost q.a l) + Grid.highCost Grid.degree p.a q.a⟩

theorem mult_ok (p q : PM) (k l : ℕ) : mult p q k l = Grid.mul p q k l := by
  simp only [mult,convolution_ok,Grid.mul,Grid.Model.product]

def entry (p : PM) : PM := ⟨(storeVec p.a).get,p.r⟩

theorem entry_ok (p : PM) : entry p = p := by simp only [entry,stored]

def candidate (x : PM) : Saved Terms :=
  let center : Disc := ⟨Grid.Disc.inverseCenter (x.a 0),0⟩
  let h : PM := ⟨fun i => if i = 0 then 0 else x.a i,0⟩
  let next := fun q : PM =>
    entry (Grid.Model.scalar center (Grid.one.sub (mult h q (shift h.a) (shift q.a)))).polynomial
  ⟨(next (next (next (next (Grid.Model.const center))))).a,70⟩

theorem candidate_ok (x : PM) : (candidate x).get = proposal x := by
  simp only [candidate,proposal,entry_ok,mult_ok]

end Fast

namespace Block

def fmul (x y : Block) : Block :=
  let p := Fast.entry x.out
  let q := Fast.entry y.out
  ⟨Fast.mult p q (shift p.a) (shift q.a),
   x.ok && y.ok && packable p.a && packable q.a⟩

theorem fmul_ok : fmul = times := by
  funext x y
  simp only [fmul,times,Fast.entry_ok,Fast.mult_ok]

def finv (x : Block) : Block :=
  let a := Fast.entry x.out
  let p := (Fast.candidate a).get
  let v := Grid.one.sub (Fast.mult ⟨p,0⟩ a (shift p) (shift a.a))
  ⟨Grid.Model.inverse a p v,x.ok && x.separated && packable p && packable a.a⟩

theorem finv_ok : finv = inv := by
  funext x
  simp only [finv,inv,Fast.entry_ok,Fast.mult_ok,Fast.candidate_ok,Grid.invert]

def fdiv (x y : Block) := x.fmul y.finv

theorem fdiv_ok : fdiv = div := by
  funext x y
  simp only [fdiv,fmul_ok,finv_ok,div]

end Block

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Producing all four initial states with the sparse product. These are the same polynomials and the same validity bits. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

def qDenom (b : Block) : Block :=
  ((Block.ofDisc (gD.mul mD)).add (Block.scalar (gD.mul (oneD.add kD)) b)).add (b.fmul b)

theorem qDenom_ok : qDenom = denom := by
  delta qDenom denom
  simp only [Block.fmul_ok]

def qEqV (b : Block) : Block :=
  ((Block.ofDisc gD).sub (Block.scalar dD b)).fdiv (qDenom b)

theorem qEqV_ok : qEqV = eqV := by
  delta qEqV eqV
  simp only [Block.fdiv_ok,qDenom_ok]

def qEqQ (b : Block) := b.fmul (qEqV b)

theorem qEqQ_ok : qEqQ = eqQ := by
  delta qEqQ eqQ
  simp only [Block.fmul_ok,qEqV_ok]

def qEqH (b : Block) := ((Block.ofDisc oneD).sub b).fmul (qEqV b)

theorem qEqH_ok : qEqH = eqH := by
  delta qEqH eqH
  simp only [Block.fmul_ok,qEqV_ok]

def qEqP (b : Block) :=
  Block.scalar gD.reciprocal (b.fmul ((Block.ofDisc dD).add (qEqQ b)))

theorem qEqP_ok : qEqP = eqP := by
  delta qEqP eqP
  simp only [Block.fmul_ok,qEqQ_ok]

def qEqA (b r : Block) :=
  ((qEqQ b).sub (Block.ofDisc (Disc.rational 9 100))).fmul r

theorem qEqA_ok : qEqA = eqA := by
  delta qEqA eqA
  simp only [qEqQ_ok,Block.fmul_ok]

def qProfileY (a : Block) :=
  (Block.scalar twoD a).fdiv (a.add (Block.ofDisc twoD))

theorem qProfileY_ok : qProfileY = profileY := by
  delta qProfileY profileY
  simp only [Block.fdiv_ok]

def qQuad (x : Block) (i j k : ℤ) :=
  (Block.ofDisc (Disc.rational i 100000000)).add
    (x.fmul ((Block.ofDisc (Disc.rational j 100000000)).add
      (Block.scalar (Disc.rational k 100000000) x)))

theorem qQuad_ok : qQuad = quad := by
  delta qQuad quad
  simp only [Block.fmul_ok]

def qApplyRow (x y r : Block) (i j k : ℤ) :=
  (qQuad x i j k).add (y.fmul r)

theorem qApplyRow_ok : qApplyRow = applyRow := by
  delta qApplyRow applyRow
  simp only [qQuad_ok,Block.fmul_ok]

def qProfileS (b a : Block) :=
  let step := qApplyRow (profileX b) (qProfileY a)
  let r := step (Block.ofDisc zeroD) 1424701 (-770773) 1298672
  let r := step r 585474 (-1674239) (-1518183)
  let r := step r 9369718 5341731 707284
  step r 52501590 (-6169842) 130873

theorem qProfileS_ok : qProfileS = profileS := by
  delta qProfileS profileS
  simp only [qApplyRow_ok,qProfileY_ok]

def qProfileT (b a : Block) :=
  let step := qApplyRow (profileX b) (qProfileY a)
  let r := step (Block.ofDisc zeroD) (-75482) 56548 (-122642)
  let r := step r (-125335) 79261 128666
  let r := step r (-338050) (-290407) 976
  step r 3001448 292770 (-45058)

theorem qProfileT_ok : qProfileT = profileT := by
  delta qProfileT profileT
  simp only [qApplyRow_ok,qProfileY_ok]

def qWeight_d (b : Block) := fieldD.add (qEqQ b)

theorem qWeight_d_ok : qWeight_d = weight_d := by
  delta qWeight_d weight_d
  simp only [qEqQ_ok]

def qZBranch (b a s : Block) := uni.sub (s.add (qProfileS b a))

theorem qZBranch_ok : qZBranch = zBranch := by
  delta qZBranch zBranch
  simp only [qProfileS_ok]

def qWBranch (b a t : Block) :=
  uni.sub ((t.add (qProfileT b a)).fmul ((qEqV b).add a))

theorem qWBranch_ok : qWBranch = wBranch := by
  delta qWBranch wBranch
  simp only [qProfileT_ok,Block.fmul_ok,qEqV_ok]

def qYBranch (b a : Block) := (qEqQ b).add a

theorem qYBranch_ok : qYBranch = yBranch := by
  delta qYBranch yBranch
  simp only [qEqQ_ok]

def qDenBranch (b a w : Block) := Block.scalar gD ((qEqV b).add (a.fmul w))

theorem qDenBranch_ok : qDenBranch = denBranch := by
  delta qDenBranch denBranch
  simp only [qEqV_ok,Block.fmul_ok]

def qPeakInput (f : Bool) (b a s t : Block) : BVec :=
  let Z := qZBranch b a s
  let W := qWBranch b a t
  let Y := qYBranch b a
  let d := qDenBranch b a W
  if f then
    let u := (((qWeight_d b).add (Y.fmul Z)).sub (Block.scalar gD ((qEqP b).fmul W))).fdiv d
    ![u,uni,Z,W]
  else
    let A := (qEqQ b).add (a.fmul Z)
    let B := (qEqV b).add (a.fmul W)
    ![(((fieldD.add A).fmul Y).fdiv d),Y,A,B]

theorem qPeakInput_ok : qPeakInput = peakInput := by
  delta qPeakInput peakInput
  simp only [qZBranch_ok,qWBranch_ok,qYBranch_ok,qDenBranch_ok,qWeight_d_ok,Block.fmul_ok,qEqP_ok,Block.fdiv_ok,qEqQ_ok,qEqV_ok]

def qBottomInput (b r s t : Block) : BVec :=
  let a := qEqA b r
  let l := (qEqV b).sub a
  let z := s.sub uni
  let w := (t.fmul l).sub uni
  let x := (uni.sub ((qEqH b).fdiv l)).fmul z
  let y := ((uni.sub b).fmul (qWeight_d b)).fdiv l
  let g := Block.scalar gD ((qEqP b).fmul t)
  let d := Block.scalar gD (uni.add (a.fmul t))
  ![((x.sub y).sub g).fdiv d,Block.ofDisc oneD.neg,z,w]

theorem qBottomInput_ok : qBottomInput = bottomInput := by
  delta qBottomInput bottomInput
  simp only [qEqA_ok,qEqV_ok,Block.fmul_ok,qEqH_ok,Block.fdiv_ok,qWeight_d_ok,qEqP_ok]

def qCrossingInput (b r s t : Block) : BVec :=
  ![r,eighth,s,(eighth.add (qEqH b)).fmul t]

theorem qCrossingInput_ok : qCrossingInput = crossingInput := by
  delta qCrossingInput crossingInput
  simp only [qEqH_ok,Block.fmul_ok]

def qStartBlocks (k : Kind) (z : BVec) : BVec :=
  match k with
  | .plain => qPeakInput false (z 0) (z 1) (z 2) (z 3)
  | .scaled => qPeakInput true (z 0) (z 1) (z 2) (z 3)
  | .minimum => qBottomInput (z 0) (z 1) (z 2) (z 3)
  | .up => qCrossingInput (z 0) (z 1) (z 2) (z 3)

theorem qStartBlocks_ok : qStartBlocks = startBlocks := by
  delta qStartBlocks startBlocks
  simp only [qPeakInput_ok,qBottomInput_ok,qCrossingInput_ok]
  funext k
  cases k <;> rfl

namespace System

def qBuild (k : Kind) (z : BVec) : System :=
  let b := z 0
  let center : BVec := ![qEqP b,qEqQ b,qEqQ b,qEqV b]
  match k with
  | .plain | .up => ⟨fun _ => nilB,uni,qEqH b,false⟩
  | .scaled => ⟨center,z 1,nilB,true⟩
  | .minimum => ⟨center,qEqA b (z 1),nilB,true⟩

theorem qBuild_ok : qBuild = build := by
  delta qBuild build
  simp only [qEqP_ok,qEqQ_ok,qEqV_ok,qEqH_ok,qEqA_ok]
  funext k
  cases k <;> rfl

def qFromBox (C : Cell) (k : Kind) (big : Bool) := qBuild k (inputs big C)

theorem qFromBox_ok : qFromBox = fromBox := by
  delta qFromBox fromBox
  simp only [System.qBuild_ok]

def qCheck (C : Cell) (k : Kind) (big : Bool) :=
  let d := qDenom (inputs big C 0)
  (qFromBox C k big).good && d.ok && d.separated

theorem qCheck_ok : qCheck = check := by
  delta qCheck check
  simp only [qDenom_ok,System.qFromBox_ok]

end System

def qFirst (C : Cell) (k : Kind) (big : Bool) := qStartBlocks k (inputs big C)

theorem qFirst_ok : qFirst = first := by
  delta qFirst first
  simp only [qStartBlocks_ok]

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Sparse evaluation of the section, the time derivative, and the denominator tests. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace System

def qPhy (a : System) (x : BVec) : BVec :=
  fun i => (a.center i).add (a.weight.fmul (x i))

theorem qPhy_ok : qPhy = phy := by
  delta qPhy phy
  simp only [Block.fmul_ok]

def qEval (a : System) (x : BVec) : BVec :=
  let y := a.qPhy x
  let v := if a.centered then nilB else x 0
  ![v.sub ((y 0).fmul (sum x)),
    ((Block.scalar gD (((y 3).fmul (x 0)).add ((a.center 0).fmul (x 3)))).sub
        ((fieldD.add (y 2)).fmul (x 1))).sub ((a.center 1).fmul (x 2)),
    Block.scalar eD ((x 1).sub (x 2)),Block.scalar fD (((x 1).sub (x 3)).add a.shiftB)]

theorem qEval_ok : qEval = eval := by
  delta qEval eval
  simp only [System.qPhy_ok,Block.fmul_ok]

def qSlope (a : System) (x v : BVec) : Block :=
  let y := a.qPhy x
  ((Block.scalar gD (((y 3).fmul (v 0)).add ((y 0).fmul (v 3)))).sub
        ((fieldD.add (y 2)).fmul (v 1))).sub ((y 1).fmul (v 2))

theorem qSlope_ok : qSlope = slope := by
  delta qSlope slope
  simp only [System.qPhy_ok,Block.fmul_ok]

end System

namespace System

def qTerminal (a : System) (X : PMVec) (w : ZVec) : Amplitude :=
  let v := (storeVec (a.qEval (liftPM X))).get
  ⟨a.params,bounds X,bounds (raw v),(a.qSlope (liftPM X) v).out.enclosure,w⟩

theorem qTerminal_ok : qTerminal = terminal := by
  delta qTerminal terminal
  simp only [System.qEval_ok,System.qSlope_ok,stored]

def qReady (a : System) (X : PMVec) : Bool :=
  let v := (storeVec (a.qEval (liftPM X))).get
  allOK v && (a.qSlope (liftPM X) v).ok

theorem qReady_ok : qReady = ready := by
  delta qReady ready
  simp only [System.qEval_ok,System.qSlope_ok,stored]

end System

def qOutPlain (skip : Bool) (b r : Block) (x : BVec) : BVec :=
  let a := (x 1).sub (qEqQ b)
  let s := ((x 1).sub (x 2)).fmul a.finv
  let v := (x 1).add (qEqH b)
  let t := ((v.sub (x 3)).fmul a.finv).fdiv v
  ![if skip then a else a.fdiv r,a,s.sub (qProfileS b a),t.sub (qProfileT b a)]

theorem qOutPlain_ok : qOutPlain = outPlain := by
  delta qOutPlain outPlain
  simp only [qEqQ_ok,Block.fmul_ok,Block.finv_ok,qEqH_ok,Block.fdiv_ok,qProfileS_ok,qProfileT_ok]

def qOutCentered (b m : Block) (x : BVec) : BVec :=
  let a := m.fmul (x 1)
  let s := ((x 1).sub (x 2)).fmul (x 1).finv
  let t := (((x 1).sub (x 3)).fmul (x 1).finv).fdiv ((qEqV b).add a)
  ![x 1,a,s.sub (qProfileS b a),t.sub (qProfileT b a)]

theorem qOutCentered_ok : qOutCentered = outCentered := by
  delta qOutCentered outCentered
  simp only [Block.fmul_ok,Block.finv_ok,Block.fdiv_ok,qEqV_ok,qProfileS_ok,qProfileT_ok]

def qExitBlocks (k : Kind) (z x : BVec) : BVec :=
  match k with
  | .plain => qOutPlain false (z 0) (z 1) x
  | .scaled => qOutCentered (z 0) (z 1) x
  | .minimum => qOutCentered (z 0) (qEqA (z 0) (z 1)) x
  | .up => qOutPlain true (z 0) (z 1) x

theorem qExitBlocks_ok : qExitBlocks = exitBlocks := by
  delta qExitBlocks exitBlocks
  simp only [qOutPlain_ok,qOutCentered_ok,qEqA_ok]
  funext k
  cases k <;> rfl

def qEntries (b a t : Block) :=
  safe (qDenom b) && safe (a.add (Block.ofDisc twoD)) && safe (qDenBranch b a (qWBranch b a t))

theorem qEntries_ok : qEntries = entries := by
  delta qEntries entries
  simp only [qDenom_ok,qDenBranch_ok,qWBranch_ok]

def qDepartures (f : Bool) (b a y : Block) :=
  let u := if f then y else y.sub (qEqQ b)
  let v := if f then (qEqV b).add (a.fmul y) else y.add (qEqH b)
  let m := if f then a.fmul y else y.sub (qEqQ b)
  safe u && safe v && safe (m.add (Block.ofDisc twoD))

theorem qDepartures_ok : qDepartures = departures := by
  delta qDepartures departures
  simp only [qEqQ_ok,qEqV_ok,Block.fmul_ok,qEqH_ok]

def qDomainTest (C : Cell) (f : Bool) (r : ℤ) (X : PMVec) (w : ZVec) : Bool :=
  let p := inputs true C
  qEntries (p 0) (p 1) (p 3) && qDepartures f (p 0) (p 1) (liftPM (bump X r w) 1)

theorem qDomainTest_ok : qDomainTest = domainTest := by
  delta qDomainTest domainTest
  simp only [qEntries_ok,qDepartures_ok]

namespace Trip

def qOut (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  qExitBlocks k (inputs big C) (liftPM t.last)

theorem qOut_ok : qOut = out := by
  delta qOut out
  simp only [qExitBlocks_ok]

def qAmp (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  (System.qFromBox C k big).qTerminal t.X t.w

theorem qAmp_ok : qAmp = amp := by
  delta qAmp amp
  simp only [System.qFromBox_ok,System.qTerminal_ok]

end Trip

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! One vector of coefficients with a shared computation of the three product sums. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

def qConvB (x y : ℕ → Block) (n : ℕ) :=
  foldB (fun i => (x i).fmul (y (n-i))) (n+1)

theorem qConvB_ok : qConvB = convB := by
  delta qConvB convB
  simp only [Block.fmul_ok]

namespace System

def qRescaled (a : System) (x : Block) :=
  if a.centered then a.weight.fmul x else x

theorem qRescaled_ok : qRescaled = rescaled := by
  delta qRescaled rescaled
  simp only [Block.fmul_ok]

def qLevel (a : System) (Y : ℕ → BVec) (i : Fin 4) (n : ℕ) :=
  (a.qRescaled (Y n i)).add (if n=0 then a.center i else nilB)

theorem qLevel_ok : qLevel = level := by
  delta qLevel level
  simp only [System.qRescaled_ok]

def qAdjustment (a : System) (x : Block) (i : Fin 4) :=
  if a.centered then (a.center i).fmul x else nilB

theorem qAdjustment_ok : qAdjustment = adjustment := by
  delta qAdjustment adjustment
  simp only [Block.fmul_ok]

end System

namespace System

def qCoeff (a : System) (Y : ℕ → BVec) (n : ℕ) : Saved BVec :=
  let t := Y n
  let p := qConvB (a.qLevel Y 0) (fun l => sum (Y l)) n
  let q := (qConvB (a.qLevel Y 3) (fun l => Y l 0) n).add (a.qAdjustment (t 3) 0)
  let r := (qConvB (a.qLevel Y 2) (fun l => Y l 1) n).add (a.qAdjustment (t 2) 1)
  ⟨![(a.unitGain (t 0)).sub p,((Block.scalar gD q).sub r).sub (Block.scalar dD (t 1)),
    Block.scalar eD ((t 1).sub (t 2)),Block.scalar fD (((t 1).sub (t 3)).add (a.delta n))],4⟩

theorem qCoeff_ok (a : System) (Y : ℕ → BVec) (n : ℕ) :
    (qCoeff a Y n).get = coeff a Y n := by
  delta qCoeff coeff
  simp only [qConvB_ok,System.qLevel_ok,System.qAdjustment_ok]

end System

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Memoized time coefficients, comparison with the proposed polynomial, and the low-order defect. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def window {α : Type} (m : ℕ) (f : ℕ → α) : Saved (ℕ → α) :=
  let v := storeVec fun i : Fin m => f i
  ⟨fun j => if p : j < m then v.get ⟨j,p⟩ else f j,m⟩

theorem window_ok {α : Type} (m : ℕ) (f : ℕ → α) : (window m f).get = f := by
  funext j
  simp [window,stored]

def savedWindow {α : Type} (m : ℕ) (f : ℕ → Saved α) : Saved (ℕ → α) :=
  let cache := window m f
  ⟨fun j => (cache.get j).get,m⟩

theorem savedWindow_ok {α : Type} (m : ℕ) (f : ℕ → Saved α) :
    (savedWindow m f).get = fun j => (f j).get := by
  simp only [savedWindow,window_ok]

def row (a : System) (X : StateSeries) (h : Terms) (l : ℕ) : Saved BVec :=
  let c := a.qCoeff (fun n => asBlocks (X n)) l
  storeVec fun i =>
    let b := ((Block.terms h).fmul (c.get i)).divide ((l+1:ℕ):ℤ)
    ⟨entry b.out,b.ok⟩

theorem row_ok (a : System) (X : StateSeries) (h : Terms) (l : ℕ) :
    (row a X h l).get = increment a X h l := by
  funext i
  simp only [row,entry_ok,stored,Block.fmul_ok,System.qCoeff_ok,increment]

def series (a : System) (x : TVec) (h : Terms) : ℕ → Saved StateSeries
  | 0 => ⟨fun _ => x,1⟩
  | n+1 =>
    let X := series a x h n
    let r := row a X.get h n
    let u := storeVec fun i => (r.get i).out.a
    ⟨fun l => if l = n+1 then u.get else X.get l,n+2⟩

theorem series_ok (a : System) (x : TVec) (h : Terms) (n : ℕ) :
    (series a x h n).get = Build.series a x h n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    funext l
    simp only [series,Build.series,Build.vec,Build.tab_eq,ih,stored,row_ok]

def charges (B : ℕ → BVec) (i : Fin 4) :=
  ∑ l ∈ Finset.range 15, ((l+1:ℕ):ℤ) * (B l i).out.r

def cost (s : System) (X : StateSeries) (h : Terms) : Saved ZVec :=
  let B := savedWindow 15 fun l => row s X h l
  storeVec fun i => charges B.get i + highCost s X h i

theorem cost_ok (s : System) (X : StateSeries) (h : Terms) :
    (cost s X h).get = fun i => lowCost s X h i + highCost s X h i := by
  simp only [cost,stored,savedWindow_ok,row_ok,charges,lowCost,charge]

def settled (s : System) (X : StateSeries) (h : Terms) (b : Account) :=
  let B := savedWindow 15 fun l => row s X h l
  decide (∀ l ∈ Finset.range 15, ∀ i, matchesTerms (B.get l i) (X (l+1) i) = true) &&
    decide (∀ i, charges B.get i + highCost s X h i ≤ b.defect i)

theorem settled_ok (s : System) (X : StateSeries) (h : Terms) (b : Account) :
    settled s X h b = paid s X h b := by
  apply Bool.eq_iff_iff.mpr
  simp only [settled,paid,correctTerms,Bool.and_eq_true,decide_eq_true_eq]
  simp only [savedWindow_ok,row_ok,charges,lowCost,charge]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Evaluate each Jacobian and each fundamental matrix once and store the Horner iterate before proceeding. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def timed (s : System) (X : StateSeries) (h : Terms) : Saved (ℕ → DMat) :=
  let v := savedWindow 16 fun n => storeVec (sample (X n))
  let t := rangeTime h
  let p := s.params
  savedWindow 16 fun n => storeMat (p.timed v.get t n)

theorem timed_ok (s : System) (X : StateSeries) (h : Terms) :
    (timed s X h).get = s.params.timed (fun n => sample (X n)) (rangeTime h) := by
  simp only [timed,stored,storedMat,savedWindow_ok]

def jac (s : System) (X : StateSeries) (h : Terms) : Saved (ℕ → DMat) :=
  let v := timed s X h
  ⟨fun n => v.get (n%16),16⟩

theorem jac_ok (s : System) (X : StateSeries) (h : Terms) :
    (jac s X h).get = Build.jac s X h := by
  funext n
  simp only [jac,timed_ok,Build.jac,Build.tab_eq,Build.dMat]

def fundamental (J : ℕ → DMat) : ℕ → Saved (ℕ → ZMat)
  | 0 => ⟨fun _ => Build.identity,1⟩
  | n+1 =>
    let D := fundamental J n
    let F : LinearData := ⟨J,D.get⟩
    let u := storeMat (fun i j => smaller (F.summed i j n) ((n+1:ℕ):ℤ))
    ⟨fun l => if l = n+1 then u.get else D.get l,n+2⟩

theorem fundamental_ok (J : ℕ → DMat) (n : ℕ) :
    (fundamental J n).get = Build.fundamental J n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    funext l
    simp only [fundamental,Build.fundamental,Build.mat,Build.tab_eq,storedMat,ih]

def integrate (C : ZMat) : ℕ → Saved ZMat
  | 0 => ⟨fun _ _ => tailTick,4⟩
  | n+1 =>
    let v := ∑ l ∈ Finset.range 19, weightTick l (15-n)
    let M := integrate C n
    storeMat fun i j => (if i = j then v else 0)+product C M.get i j

theorem integrate_ok (C : ZMat) (n : ℕ) :
    (integrate C n).get = nest C n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    funext i j
    simp only [integrate,storedMat,nest,ih]

def balanced (a : Account) :=
  let H := integrate a.C 16
  acceptableRows a.C && decide (
    0 ≤ a.u ∧ ∀ i, 0 ≤ a.force i ∧ 0 ≤ a.q i ∧
      action a.P a.input i ≤ a.head i ∧
      a.defect i + action a.L a.input i + action a.R a.head i ≤ a.force i ∧
      action H.get a.force i + up a.u (action H.get a.q i) ≤ a.radius i ∧
      a.radius i < a.outer i)

theorem balanced_ok (a : Account) : balanced a = a.good := by
  apply Bool.eq_iff_iff.mpr
  simp only [balanced,Account.good,Bool.and_eq_true,decide_eq_true_eq]
  simp only [integrate_ok,Account.H,intMatrix]

def good (p : Panel) (s : System) :=
  let j := timed s p.X p.h
  let d : LinearData := ⟨j.get,p.D⟩
  balanced p.a && d.certify p.a && settled s p.X p.h p.a &&
    p.a.nonlinear s.params (rangeTime p.h)

theorem good_ok (p : Panel) (s : System) : good p s = p.good s := by
  simp only [good,balanced_ok,timed_ok,settled_ok,Panel.good,Panel.linear]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The accelerated panel builder has exactly the values of the specified iteration, even if a test later fails. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def search (p : Parameters) (H : ZMat) (head linear : ZVec) (u : ℤ) :
    ℕ → ZVec → ZVec × ZVec × ZVec
  | 0,r => (r,r,0)
  | n+1,r =>
    let outer := storeVec fun i => r i+larger (r i) 100+1
    let x := storeVec fun i => head i + outer.get i
    let q := storeVec (p.dual x.get x.get)
    let y := storeVec fun i => linear i+up u (action H q.get i)
    if ∀ i, y.get i < outer.get i then (outer.get,y.get,q.get)
    else search p H head linear u n y.get

theorem search_ok (p : Parameters) (H : ZMat) (head linear : ZVec) (u : ℤ)
    (n : ℕ) (r : ZVec) : search p H head linear u n r = Build.search p H head linear u n r := by
  induction n generalizing r with
  | zero => rfl
  | succ n ih =>
    rw [search,Build.search]
    simp only [stored,Build.tab_eq,ih]

def account (s : System) (X : StateSeries) (h : Terms) (F : LinearData) (b : ZVec) : Account :=
  let p := s.params
  let C := storeMat fun i j =>
    if i = j then max 0 (F.diag i+F.sigma i i+scale) else F.off i j+F.sigma i j
  let P := storeMat fun i j =>
    (((Finset.range 13).sup (fun l => (F.charge i j l).toNat) : ℕ) : ℤ)
  let L := storeMat fun i j => LinearData.fee+F.excess i j
  let R := storeMat F.sigma
  let H := integrate C.get 16
  let defect := cost s X h
  let head := storeVec (action P.get b)
  let force := storeVec fun i => defect.get i + action L.get b i + action R.get head.get i
  let u := up (rangeTime h).cap p.scale.cap
  let linear := storeVec (action H.get force.get)
  let (outer,radius,q) := search p H.get head.get linear.get u 16 linear.get
  ⟨C.get,P.get,L.get,R.get,b,head.get,defect.get,force.get,q,u,outer,radius⟩

theorem account_ok (s : System) (X : StateSeries) (h : Terms) (F : LinearData) (b : ZVec) :
    account s X h F b = Build.account s X h F b := by
  simp only [account,Build.account,Build.comparison,Build.norm,Build.residual,Build.mat,
    Build.tab_eq,stored,storedMat,integrate_ok,Build.integrate_eq,cost_ok,search_ok]

def panel (s : System) (x : TVec) (b : ZVec) (h : Terms) : Panel :=
  let X := series s x h 15
  let J := jac s X.get h
  let D := fundamental J.get 12
  ⟨h,X.get,D.get,account s X.get h ⟨J.get,D.get⟩ b⟩

theorem panel_ok (s : System) (d : Family) (h : Terms) :
    panel s d.x d.span h = Build.panel s d h := by
  simp only [panel,Build.panel,Build.vec,Build.tab_eq,series_ok,jac_ok,
    fundamental_ok,account_ok]

def stage (a : Block) : Block := ⟨entry a.out,a.ok⟩

def freeze (s : System) : System :=
  let u := storeVec fun i => stage (s.center i)
  ⟨u.get,stage s.weight,stage s.shiftB,s.centered⟩

theorem freeze_ok (s : System) : freeze s = s := by
  simp only [freeze,stage,stored,entry_ok]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Multisets of numeric columns implement the changing finite index types in the specification. All zero-column omissions and all rounding charges are preserved. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

structure Bundle where
  x : TVec
  v : Multiset ZVec

def compress (d : Family) : Bundle := ⟨d.x,Finset.univ.val.map d.V⟩

namespace Bundle

def span (d : Bundle) : ZVec := fun i => (d.v.map fun a => |a i|).sum

theorem span_ok (d : Family) : (compress d).span = d.span := by
  funext i
  simp only [compress,span,Family.span,Multiset.map_map,Function.comp_def]
  rfl

theorem length_ok (d : Family) : (compress d).v.card = Fintype.card d.ι := by
  simp only [compress,Multiset.card_map]
  rfl

def source (X : PMVec) : Bundle :=
  let v := storeVec fun i => entry (X i)
  compress (Family.initial v.get)

theorem source_ok (X : PMVec) : source X = compress (Family.initial X) := by
  simp only [source,stored,entry_ok]

def more (b : Bundle) (p : Panel) : Saved ZVec :=
  let n := (b.v.card:ℤ)*4
  storeVec fun i => p.a.radius i+n

theorem more_ok (d : Family) (p : Panel) : ((compress d).more p).get = p.out d := by
  funext i
  simp only [more,length_ok,stored,Panel.out]

def added (r : ZVec) : Multiset ZVec := Finset.univ.val.map (activeBox r)

def next (b : Bundle) (p : Panel) : Bundle :=
  let r := b.more p
  let M := storeMat p.endMatrix
  let u := (b.v.map fun x => storeVec (action M.get x)).map Saved.get
  let w := added r.get
  ⟨(storeMat (∑ l ∈ Finset.range 16, p.X l)).get,u+w⟩

theorem sum_map {α β γ : Type} [Fintype α] [Fintype β] (f : α → γ) (g : β → γ) :
    (Finset.univ : Finset (α ⊕ β)).val.map (Sum.elim f g) =
    (Finset.univ : Finset α).val.map f + (Finset.univ : Finset β).val.map g := by
  rw [← Finset.univ_disjSum_univ,Finset.val_disjSum]
  simp [Multiset.disjSum,Multiset.map_add,Multiset.map_map,Function.comp_def]

theorem next_ok (d : Family) (p : Panel) : (compress d).next p = compress (p.carry d) := by
  simp only [next,storedMat,more_ok]
  simp only [compress,Panel.carry,Multiset.map_map,Function.comp_def,stored]
  congr 1
  exact (sum_map (p.image d) (activeBox (p.out d))).symm

def valid (b : Bundle) (p : Panel) (s : System) :=
  let r := storeVec b.span
  good p s && decide (∀ i, r.get i ≤ p.a.input i ∧ ∀ k, b.x i k = p.X 0 i k)

theorem valid_ok (d : Family) (p : Panel) (s : System) :
    (compress d).valid p s = p.stepOK d s := by
  apply Bool.eq_iff_iff.mpr
  simp only [valid,Panel.stepOK,Bool.and_eq_true,decide_eq_true_eq]
  simp only [good_ok,stored,span_ok]
  rfl

def stop (b : Bundle) : Saved PMVec :=
  storeVec fun i => ⟨b.x i,b.span i⟩

theorem stop_ok (d : Family) : (compress d).stop.get = d.endBox := by
  funext i
  simp only [stop,stored,span_ok,Family.endBox]
  rfl

end Bundle

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The discrete time predictor with cached jets. Signed truncation is retained exactly. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def rough (s : System) (v : ZVec) (h : ℤ) : ℕ → Saved (ℕ → ZVec)
  | 0 => ⟨fun _ => v,1⟩
  | j+1 =>
    let x := rough s v h j
    let r := Build.roughRhs s x.get j
    let w := storeVec (fun i => Int.tdiv (down h (r i)) ((j+1:ℕ):ℤ))
    ⟨fun n => if n=j+1 then w.get else x.get n,j+2⟩

theorem rough_ok (s : System) (v : ZVec) (h : ℤ) (j : ℕ) :
    (rough s v h j).get = Build.roughTerms s v h j := by
  induction j with
  | zero => rfl
  | succ j ih =>
    funext l
    simp only [rough,Build.roughTerms,Build.tab_eq,stored,ih]

def step (s : System) (v : ZVec) (h : ℤ) : Saved ZVec :=
  let x := rough s v h 15
  storeVec (fun i => ∑ n ∈ Finset.range 16, x.get n i)

theorem step_ok (s : System) (v : ZVec) (h : ℤ) :
    (step s v h).get = Build.roughStep s v h := by
  funext i
  simp only [step,Build.roughStep,Build.tab_eq,stored,rough_ok]

def refineTime (s : System) (x : ZVec) (w : ℤ) : ℕ → ℤ
  | 0 => w
  | n+1 =>
    let r := refineTime s x w n
    let y := step s x r
    let dx := storeVec (Build.direct s y.get)
    let J := s.params.jac (fun i => ⟨y.get i,0⟩)
    let v := ∑ k, down (dx.get k) (J 1 k).c
    r + quotient (dx.get 1) (-v)

theorem refine_ok (s : System) (x : ZVec) (w : ℤ) (n : ℕ) :
    refineTime s x w n = Build.refineTime s x w n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [refineTime,Build.refineTime]
    simp only [ih,stored,step_ok]

def locateTime (s : System) (peak : Bool) (level : ℤ) :
    ℕ → ℕ → ZVec → ℤ → ℤ
  | 0,_,_,_ => 0
  | left+1,i,x,m =>
    let y := step s x Build.step
    let n := Build.direct s y.get 1
    let t := (i:ℤ)*Build.step
    let threshold := if peak then 16*scale/5 else scale/4
    if t > threshold ∧ 0 < m ∧ n ≤ 0 ∧ (peak = true ∨ level < y.get 1) then
      t + refineTime s x (down Build.step (quotient m (m-n))) 5
    else locateTime s peak level left (i+1) y.get n

theorem locateTime_ok (s : System) (peak : Bool) (level : ℤ) (left i : ℕ) (x : ZVec) (m : ℤ) :
    locateTime s peak level left i x m = Build.locateTime s peak level left i x m := by
  induction left generalizing i x m with
  | zero => rfl
  | succ l ih =>
    rw [locateTime,Build.locateTime]
    simp only [ih,step_ok,refine_ok]

def predict (s : System) (X : TVec) (k : Kind) (q : ℤ) :=
  let x := storeVec (Build.heights X)
  locateTime s (Build.isPeak k) (if s.centered then 0 else q) 240 0 x.get (Build.direct s x.get 1)

theorem predict_ok (s : System) (X : TVec) (k : Kind) (q : ℤ) :
    predict s X k q = Build.predict s X k q := by
  simp only [predict,Build.predict,stored,locateTime_ok]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The refocusing rule, polynomial correction to the time, and repetitions in chronological order. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def focus (s : System) (X : TVec) (dt a : ℤ) : Saved Terms :=
  if a = 0 then ⟨Build.constant dt,70⟩ else
    let x := storeVec (Build.heights X)
    let h := storeVec (Build.direct s x.get)
    let w := storeVec (fun i =>
      let mag := max (scale/1000) (Build.base s i+down (Build.factor s) (x.get i))
      quotient (h.get i) (down mag mag))
    let rate := ∑ i, down (w.get i) (h.get i)
    storeVec fun j : Index => if j = 0 then dt else if j.val ≤ 7 then
      -down (down a dt) (quotient (∑ i, down (w.get i) (X i j)) rate) else 0

theorem focus_ok (s : System) (X : TVec) (dt a : ℤ) :
    (focus s X dt a).get = Build.refocus s X dt a := by
  funext j
  rw [focus,Build.refocus]
  split <;> simp only [stored,Build.tab_eq]

theorem stage_ok (p : Block) : stage p = Build.stage p := by
  simp only [stage,entry_ok,Build.stage,Build.entry,Build.tab_eq]

def prediction (Y : StateSeries) (u : Block) : ℕ → Block
  | 0 => nilB
  | j+1 =>
    let n := 5-j
    let item := Block.scalar (Disc.rational n 1) (Block.terms (Y n 1))
    stage (item.add (u.fmul (prediction Y u j)))

theorem prediction_ok (Y : StateSeries) (u : Block) (n : ℕ) :
    prediction Y u n = Build.prediction Y u n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [prediction,Build.prediction]
    simp only [stage_ok,Block.fmul_ok,ih]

def improve (Y : StateSeries) (a : Disc) : ℕ → Saved Terms
  | 0 => ⟨0,70⟩
  | n+1 =>
    let q := Block.terms (improve Y a n).get
    storeVec (q.add (Block.scalar a (prediction Y q 5))).out.a

theorem improve_ok (Y : StateSeries) (a : Disc) (n : ℕ) :
    (improve Y a n).get = Build.improve Y a n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    funext j
    simp only [improve,Build.improve,Build.tab_eq,stored,ih,prediction_ok]

def shiftTime (s : System) (X : TVec) : Saved Terms :=
  let Y := series s X (Build.constant scale) 5
  improve Y.get ⟨quotient scale (-2*Y.get 2 1 0),0⟩ 5

theorem shiftTime_ok (s : System) (X : TVec) : (shiftTime s X).get = Build.shiftTime s X := by
  funext i
  simp only [shiftTime,series_ok,improve_ok,Build.shiftTime,Build.vec,Build.tab_eq]

def flatten (a : List Panel × Family) := (a.1,compress a.2)

def advance (s : System) (old : List Panel × Bundle) (h : Terms) :=
  let b := storeVec old.2.span
  let p := panel s old.2.x b.get h
  (p::old.1,old.2.next p)

theorem advance_ok (s : System) (old : List Panel × Family) (h : Terms) :
    advance s (flatten old) h = flatten (Build.advance s old h) := by
  have x (a : Family) : (compress a).x = a.x := rfl
  simp only [advance,flatten,stored,Bundle.span_ok,x,panel_ok,Bundle.next_ok,Build.advance]

def evolve (s : System) (dt a : ℤ) (d : Bundle) : ℕ → List Panel × Bundle
  | 0 => ([],d)
  | j+1 =>
    let q := evolve s dt a d j
    advance s q (focus s q.2.x dt a).get

theorem evolve_ok (s : System) (dt a : ℤ) (d : Family) (n : ℕ) :
    evolve s dt a (compress d) n = flatten (Build.evolve s dt a d n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [evolve, Build.evolve]
    simp only [ih,focus_ok,advance_ok]
    rfl

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Evaluation of a whole proposed return including the local tube searches and the second slope guard. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def velocities (p : Parameters) (x v : DVec) (r : ℤ) : ℕ → ZVec → Saved ZVec
  | 0,w => ⟨w,4⟩
  | n+1,w =>
    let c := storeVec (accBound p x r w)
    let d := storeVec (fun i => (v i).cap+up r (c.get i))
    if ∀ i, d.get i < w i then ⟨w,4⟩
    else velocities p x v r n
      (storeVec (fun i => if d.get i < w i then w i else Build.enlarge (d.get i))).get

theorem velocities_ok (p : Parameters) (x v : DVec) (r : ℤ) (n : ℕ) (w : ZVec) :
    (velocities p x v r n w).get = Build.velocities p x v r n w := by
  induction n generalizing w with
  | zero => rfl
  | succ n ih =>
    rw [velocities,Build.velocities]
    simp only [stored,Build.tab_eq]
    split
    · rfl
    · exact ih _

def tube (a : Amplitude) (r : ℤ) : Amplitude :=
  let v := storeVec (fun i => Build.enlarge (a.v i).cap)
  { a with w := (velocities a.p a.x a.v r 32 v.get).get }

theorem tube_ok (a : Amplitude) (r : ℤ) : tube a r = Build.tube a r := by
  simp only [tube,stored,velocities_ok,Build.tube,Build.tab_eq]

def locate (a : Amplitude) : ℕ → ℤ → ℤ × ZVec
  | 0,_ => (0,0)
  | n+1,m =>
    let r := m+larger m 25+1
    let x := tube a r
    let den := x.margin r
    if (x.v 1).cap < down den r then (r,x.w)
    else locate a n (max m (ratioUp (x.v 1).cap den))

theorem locate_ok (a : Amplitude) (n : ℕ) (m : ℤ) : locate a n m = Build.locate a n m := by
  induction n generalizing m with
  | zero => rfl
  | succ n ih =>
    rw [locate,Build.locate]
    simp only [tube_ok,ih]

theorem cache_ok (x : PMVec) : Build.cache x = x := by
  funext i
  simp only [Build.cache,Build.entry,Build.tab_eq]

def finish (s : System) (big : Bool) (ps : List Panel) (d : Bundle) : Proposal :=
  let X := d.stop
  let a := s.qTerminal X.get 0
  let q := locate a 10 (ratioUp (a.v 1).cap (steep a.s))
  let w := if big then (tube (s.qTerminal (bump X.get q.1 q.2) 0) (larger scale 500)).w else 0
  ⟨ps,q.1,q.2,w⟩

theorem finish_ok (s : System) (big : Bool) (ps : List Panel) (d : Family) :
    finish s big ps (compress d) = Build.finish s big ps d := by
  simp only [finish,Bundle.stop_ok,System.qTerminal_ok,tube_ok,locate_ok,Build.finish,cache_ok]

def generate (C : Cell) (k : Kind) (big : Bool) : Proposal :=
  let s := freeze (System.qFromBox C k big)
  let d := Bundle.source (raw (qFirst C k big))
  let b := inputs big C 0
  let z := inputs big C 1
  let T := predict s d.x k ((qEqQ b).out.a 0)
  let n := (larger (12*T) scale).toNat
  let a := Build.gain k (b.out.a 0) (z.out.a 0)
  let q := evolve s (T/n) a d n
  let r := advance s q (shiftTime s q.2.x).get
  finish s big r.1 r.2

theorem generate_ok (C : Cell) (k : Kind) (big : Bool) :
    generate C k big = Build.generate C k big := by
  have x (a : Family) : (compress a).x = a.x := rfl
  have fst (a : List Panel × Family) : (flatten a).1 = a.1 := rfl
  have snd (a : List Panel × Family) : (flatten a).2 = compress a.2 := rfl
  simp only [generate,Build.generate,freeze_ok,System.qFromBox_ok,Bundle.source_ok,
    qFirst_ok,qEqQ_ok,Build.freeze_eq,cache_ok,x,predict_ok,evolve_ok,shiftTime_ok,
    advance_ok,fst,snd,finish_ok]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Check the proposed panels from the initial state. The entire computation of that sequence is shared between the output and the validation tests. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

def replay (s : System) (X : PMVec) : List Panel → Bundle × Bool
  | [] => (Bundle.source X,true)
  | p :: t =>
    let q := replay s X t
    (q.1.next p,q.2 && q.1.valid p s)

theorem replay_ok (s : System) (X : PMVec) (ps : List Panel) :
    replay s X ps = (compress (run s X ps).1,(run s X ps).2) := by
  induction ps with
  | nil => simp only [replay,Bundle.source_ok,run]
  | cons p t ih =>
    simp only [replay,ih,Bundle.next_ok,Bundle.valid_ok,run]

def stamps : List Terms → Terms × Bool
  | [] => (0,true)
  | p :: t =>
    let v := stamps t
    let x := storeVec (v.1+p)
    (x.get,v.2 && decide ((Grid.Model.mk x.get 0).enclosure.r < x.get 0))

theorem stamps_ok (ts : List Terms) : stamps ts = clockRun ts := by
  induction ts with
  | nil => rfl
  | cons p t ih =>
    rw [stamps,clockRun]
    simp only [ih,stored]

structure Result where
  trip : Trip
  ok : Bool
  out : Output

def clockPositive (t : PM) := decide (0 < t.enclosure.c - t.enclosure.r)

def review (v : Proposal) (C : Cell) (k : Kind) (big : Bool) : Result :=
  let s := freeze (System.qFromBox C k big)
  let x := storeVec (qFirst C k big)
  let z := replay s (raw x.get) v.ps
  let ts := v.ps.map Panel.h
  let c := stamps ts
  let t : Trip := ⟨ts,⟨c.1,v.r⟩,z.1.stop.get,v.w⟩
  let y := storeVec (t.qOut C k big)
  let b := interior C && System.qCheck C k big && allOK x.get &&
    c.2 && clockPositive t.T &&
    s.qReady t.X && (s.qTerminal t.X t.w).correction t.T.r &&
    allOK y.get && !v.ps.isEmpty && z.2
  ⟨t,b,reading y.get⟩

theorem review_ok (v : Proposal) (C : Cell) (k : Kind) (big : Bool) :
    review v C k big =
      ⟨v.trip C k big,v.works C k big,reading ((v.trip C k big).out C k big)⟩ := by
  simp only [review,freeze_ok,System.qFromBox_ok,stored,qFirst_ok,replay_ok,stamps_ok,
    Bundle.stop_ok,Trip.qOut_ok,System.qCheck_ok,System.qReady_ok,System.qTerminal_ok,
    Proposal.works,Proposal.trip,Proposal.stop,Trip.amp]
  rfl

def core (d : Record) (v : Proposal) (f : Bool) (x : Result) :=
  let C := d.cell
  let k := peakKind f
  let t := x.trip
  let s := freeze (System.qFromBox C k true)
  x.ok && qDomainTest C f t.T.r t.X t.w && equalPM t.T d.time &&
    compareOutputs x.out d.out && s.qReady t.last &&
    (s.qTerminal t.last v.guardW).guard (Grid.larger Grid.scale 500)

theorem core_ok (d : Record) (v : Proposal) (f : Bool) :
    core d v f (review v d.cell (peakKind f) true) = v.verifies d f := by
  simp only [core,review_ok,freeze_ok,System.qFromBox_ok,qDomainTest_ok,System.qReady_ok,
    System.qTerminal_ok,Proposal.verifies]

def returned (C : Cell) (k : Kind) (big : Bool) := review (generate C k big) C k big

theorem returned_ok (C : Cell) (k : Kind) (big : Bool) :
    returned C k big =
      let v := Build.generate C k big
      Result.mk (v.trip C k big) (v.works C k big) (reading ((v.trip C k big).out C k big)) := by
  simp only [returned,generate_ok,review_ok]

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A second expression for the very same closed computation. These are unconditional identities of Booleans, not assumptions about the data. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace Fast

open Plans

def oneCore (d : Record) :=
  let f := small d.cell
  let k := peakKind f
  let v := generate d.cell k true
  core d v f (review v d.cell k true)

theorem oneCore_ok : oneCore = inspectCore Build.generate := by
  funext d
  simp only [oneCore,core_ok,generate_ok,inspectCore]

def fits (x : Result) (u : Envelope) := x.ok && inside u x.out

def one (u : Envelope) (C : Cell) :=
  let k := peakKind (small C)
  fits (returned C k false) u

theorem one_ok (u : Envelope) : one u = send Build.generate u := by
  funext C
  simp only [one,returned_ok,fits,send,Proposal.delivers]

def within (k : Kind) (T : List Envelope) (C : Cell) :=
  let x := returned C k false
  T.any fun u => starts u C && fits x u

theorem within_ok (k : Kind) (T : List Envelope) :
    within k T = fun C => (Build.generate C k false).enters C k T := by
  funext C
  simp only [within,returned_ok,fits,Proposal.enters,Proposal.delivers]

def job (j : Job) := j.plan.every (one (transferLimit j)) j.root
def stripe (r : Row) :=
  (below r).every (one (belowLimit r)) (rootAt r (lowStrip r)) &&
    (above r).every (one (aboveLimit r)) (rootAt r (highStrip r))

theorem job_ok : job = inspect Build.generate := by
  funext j
  simp only [job,one_ok,inspect]

theorem stripe_ok : stripe = inspectRow Build.generate := by
  funext r
  simp only [stripe,one_ok,inspectRow]

def test (t : Collection) :=
  trough.every (within .minimum minima) troughRoot &&
    upward.every (within .up upwardLimits) upwardRoot &&
    jobs.all job && rows.all stripe && t.all (fun d => d.2.all oneCore)

theorem test_ok (t : Collection) : test t = checkAll Build.generate t := by
  simp only [test,checkAll,within_ok,job_ok,stripe_ok,oneCore_ok]

theorem certificate {t : Collection} (x : test t = true) : Ledger IntegerRun t :=
  checked ((test_ok t).symm.trans x)

end Fast

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.convolution_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.mult_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.fmul_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.finv_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Block.fdiv_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.qFirst_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.qFromBox_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.qCheck_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.qTerminal_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.qReady_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.qDomainTest_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.qOut_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Trip.qAmp_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.System.qCoeff_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.series_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.cost_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.settled_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.jac_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.fundamental_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.integrate_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.good_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.search_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.account_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.panel_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.freeze_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.Bundle.span_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.Bundle.next_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.Bundle.valid_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.Bundle.stop_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.rough_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.step_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.refine_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.locateTime_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.predict_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.focus_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.shiftTime_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.advance_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.evolve_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.velocities_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.locate_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.finish_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.generate_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.replay_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.stamps_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.review_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.core_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.returned_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.oneCore_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.one_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.within_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.test_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Fast.certificate
```

### File `results/AASSingle.lean`

```lean
/-
Single-pass evaluation of one return and every required arithmetic test.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The predictor, polynomial propagation, enclosure and acceptance data agree
with the ordinary specification. Equivalence is proved for arbitrary cells,
including inputs for which the test would fail.
-/
import AASFast

set_option format.width 180

/-! Coefficients through order n depend only on the prefix of the time series through order n. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

theorem fold_congr {f g : ℕ → Block} {n : ℕ} (a : ∀ i < n, f i = g i) :
    foldB f n = foldB g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [foldB,foldB,ih (fun i h => a i (by omega)),a n (by omega)]

theorem conv_congr {x y u v : ℕ → Block} {n : ℕ}
    (a : ∀ i ≤ n, x i = u i) (b : ∀ i ≤ n, y i = v i) :
    convB x y n = convB u v n := by
  apply fold_congr
  intro i h
  simp only [a i (by omega),b (n-i) (by omega)]

theorem coeff_congr {s : System} {X Y : ℕ → BVec} {n : ℕ} (a : ∀ i ≤ n, X i = Y i) :
    s.coeff X n = s.coeff Y n := by
  have t (k : Fin 4) (i : ℕ) (h : i ≤ n) : s.level X k i = s.level Y k i := by
    simp only [System.level,a i h]
  have u (k : Fin 4) (i : ℕ) (h : i ≤ n) : X i k = Y i k := by rw [a i h]
  have d : convB (s.level X 0) (fun l => System.sum (X l)) n =
      convB (s.level Y 0) (fun l => System.sum (Y l)) n :=
    conv_congr (t 0) (fun l h => congrArg System.sum (a l h))
  have e : convB (s.level X 3) (fun l => X l 0) n =
      convB (s.level Y 3) (fun l => Y l 0) n := conv_congr (t 3) (u 0)
  have f : convB (s.level X 2) (fun l => X l 1) n =
      convB (s.level Y 2) (fun l => Y l 1) n := conv_congr (t 2) (u 1)
  simp only [System.coeff,d,e,f,a n le_rfl]

theorem same {s : System} {X Y : StateSeries} {h : Terms} {n : ℕ}
    (a : ∀ i ≤ n, X i = Y i) :
    increment s X h n = increment s Y h n := by
  have t : s.coeff (fun l => asBlocks (X l)) n = s.coeff (fun l => asBlocks (Y l)) n :=
    coeff_congr (fun l h => congrArg asBlocks (a l h))
  funext i
  simp only [increment,t]

def extend (s : System) (X : StateSeries) (h : Terms) (n : ℕ) : StateSeries :=
  fun l => if l = n+1 then (fun i => (increment s X h n i).out.a) else X l

theorem extended (s : System) (X : StateSeries) (h : Terms) (n : ℕ) {l : ℕ} (a : l ≤ n) :
    increment s (extend s X h n) h l = increment s X h l := by
  apply same
  intro i v
  exact if_neg (by omega : i ≠ n+1)

theorem agree (s : System) (x : TVec) (h : Terms) (n : ℕ) :
    extend s (Build.series s x h n) h n = Build.series s x h (n+1) := by
  funext l
  simp only [extend,Build.series,Build.vec,Build.tab_eq]

theorem zero (s : System) (x : TVec) (h : Terms) (n : ℕ) :
    Build.series s x h n 0 = x := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [←agree]
    simp only [extend,Ne.symm (Nat.succ_ne_zero n),if_false,ih]

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! A single pass builds the proposed time coefficients and the exact sum of their local error charges. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

structure Jet where
  X : StateSeries
  cost : ZVec
  ok : Bool

def table (s : System) (x : TVec) (h : Terms) : ℕ → Jet
  | 0 => ⟨fun _ => x,0,true⟩
  | n+1 =>
    let j := table s x h n
    let r := Fast.row s j.X h n
    let a := storeVec fun i => (r.get i).out.a
    let c := storeVec fun i => j.cost i + ((n+1:ℕ):ℤ)*(r.get i).out.r
    ⟨fun l => if l=n+1 then a.get else j.X l,c.get,j.ok && allOK r.get⟩

theorem table_X (s : System) (x : TVec) (h : Terms) (n : ℕ) :
    (table s x h n).X = Build.series s x h n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [table,← agree]
    funext l
    simp only [stored,Fast.row_ok,ih,extend]

theorem table_cost (s : System) (x : TVec) (h : Terms) (n : ℕ) (i : Fin 4) :
    (table s x h n).cost i = ∑ l ∈ Finset.range n, charge s (Build.series s x h n) h l i := by
  induction n with
  | zero => simp [table]
  | succ n ih =>
    rw [table,←agree,Finset.sum_range_succ]
    simp only [stored,Fast.row_ok,table_X,ih,charge,extended s _ h n le_rfl]
    congr 1
    apply Finset.sum_congr rfl
    intro l a
    rw [extended s _ h n (Finset.mem_range.mp a).le]

def confirmed (s : System) (X : StateSeries) (h : Terms) (n : ℕ) :=
  ∀ l ∈ Finset.range n, ∀ i, matchesTerms (increment s X h l i) (X (l+1) i) = true

theorem confirm_next (s : System) (X : StateSeries) (h : Terms) (n : ℕ) :
    confirmed s (extend s X h n) h (n+1) ↔
      confirmed s X h n ∧ allOK (increment s X h n) = true := by
  have before (l : ℕ) (a : l ∈ Finset.range n) :
      extend s X h n (l+1) = X (l+1) := by
    have := Finset.mem_range.mp a
    exact if_neg (by omega : l+1 ≠ n+1)
  have last : ∀ i, matchesTerms (increment s (extend s X h n) h n i)
      (extend s X h n (n+1) i) = true ↔ (increment s X h n i).ok = true := by
    intro i
    rw [extended s X h n le_rfl]
    simp [extend,matchesTerms]
  simp only [confirmed,Finset.range_add_one,Finset.forall_mem_insert,last,allOK,decide_eq_true_eq]
  rw [and_comm]
  apply and_congr_left
  intro _
  apply forall_congr'
  intro l
  apply forall_congr'
  intro a
  rw [before l a,extended s X h n (Finset.mem_range.mp a).le]

theorem table_ok (s : System) (x : TVec) (h : Terms) (n : ℕ) :
    (table s x h n).ok = true ↔ confirmed s (Build.series s x h n) h n := by
  induction n with
  | zero => simp [table,confirmed]
  | succ n ih =>
    rw [table,←agree,confirm_next]
    simp only [Bool.and_eq_true,ih,Fast.row_ok,table_X]

theorem table_correct (s : System) (x : TVec) (h : Terms) :
    (table s x h 15).ok = correctTerms s (Build.series s x h 15) h := by
  apply Bool.eq_iff_iff.mpr
  rw [table_ok,correctTerms,decide_eq_true_eq]
  rfl

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The accumulated defect and all of the radii agree with the separate construction and check. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

def balance (s : System) (h : Terms) (F : LinearData) (b defect : ZVec) : Account :=
  let p := s.params
  let C := storeMat fun i j =>
    if i = j then max 0 (F.diag i+F.sigma i i+scale) else F.off i j+F.sigma i j
  let P := storeMat fun i j =>
    (((Finset.range 13).sup (fun l => (F.charge i j l).toNat) : ℕ) : ℤ)
  let L := storeMat fun i j => LinearData.fee+F.excess i j
  let R := storeMat F.sigma
  let H := Fast.integrate C.get 16
  let head := storeVec (action P.get b)
  let force := storeVec fun i => defect i + action L.get b i + action R.get head.get i
  let u := up (rangeTime h).cap p.scale.cap
  let linear := storeVec (action H.get force.get)
  let (outer,radius,q) := Fast.search p H.get head.get linear.get u 16 linear.get
  ⟨C.get,P.get,L.get,R.get,b,head.get,defect,force.get,q,u,outer,radius⟩

def due (s : System) (h : Terms) (X : StateSeries) : ZVec :=
  fun i => lowCost s X h i + highCost s X h i

theorem balance_ok (s : System) (X : StateSeries) (h : Terms) (F : LinearData) (b : ZVec) :
    balance s h F b (due s h X) = Build.account s X h F b := by
  rw [← Fast.account_ok]
  delta due
  simp only [balance,Fast.account,Fast.cost_ok]

theorem balance_defect (s : System) (h : Terms) (F : LinearData) (b d : ZVec) :
    (balance s h F b d).defect = d := by
  rfl

theorem balance_input (s : System) (h : Terms) (F : LinearData) (b d : ZVec) :
    (balance s h F b d).input = b := by
  rfl

def build (s : System) (x : TVec) (b : ZVec) (h : Terms) : Panel × Bool :=
  let j := table s x h 15
  let J := Fast.jac s j.X h
  let D := Fast.fundamental J.get 12
  let d := storeVec fun i => j.cost i + highCost s j.X h i
  let a := balance s h ⟨J.get,D.get⟩ b d.get
  (⟨h,j.X,D.get,a⟩,j.ok)

theorem build_ok (s : System) (d : Family) (h : Terms) :
    (build s d.x d.span h).1 = Build.panel s d h := by
  have cost : (table s d.x h 15).cost = lowCost s (Build.series s d.x h 15) h := by
    funext i
    exact table_cost _ _ _ _ _
  have bill : (fun i => lowCost s (Build.series s d.x h 15) h i +
      highCost s (Build.series s d.x h 15) h i) = due s h (Build.series s d.x h 15) := rfl
  simp only [build,stored,table_X,cost,bill,balance_ok,Fast.jac_ok,Fast.fundamental_ok,
    Build.panel,Build.vec,Build.tab_eq]

theorem account_paid (s : System) (X : StateSeries) (h : Terms) (F : LinearData) (b : ZVec) :
    paid s X h (Build.account s X h F b) = correctTerms s X h := by
  rw [←balance_ok,paid,balance_defect]
  simp [due]

theorem panel_paid (s : System) (d : Family) (h : Terms) :
    let p := Build.panel s d h
    paid s p.X p.h p.a = (build s d.x d.span h).2 := by
  simp only [Build.panel,Build.vec,Build.tab_eq,account_paid,build,table_correct]

theorem panel_input (s : System) (d : Family) (h : Terms) :
    (Build.panel s d h).a.input = d.span := by
  simp only [Build.panel,Build.tab_eq,←balance_ok,balance_input]

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Check each panel when it is produced and transport the multiset of columns only once. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

def valid (s : System) (p : Panel) (ok : Bool) :=
  let v := Fast.timed s p.X p.h
  let d : LinearData := ⟨v.get,p.D⟩
  Fast.balanced p.a && d.certify p.a && ok && p.a.nonlinear s.params (rangeTime p.h)

theorem valid_ok (s : System) (p : Panel) :
    valid s p (paid s p.X p.h p.a) = p.good s := by
  simp only [valid,Fast.balanced_ok,Fast.timed_ok,Panel.good,Panel.linear]

theorem initial (s : System) (d : Family) (h : Terms) :
    (Build.panel s d h).X 0 = d.x := by
  simp only [Build.panel,Build.vec,Build.tab_eq,zero]

theorem step_ok (s : System) (d : Family) (h : Terms) :
    valid s (build s d.x d.span h).1 (build s d.x d.span h).2 =
      (Build.panel s d h).stepOK d s := by
  have t := panel_paid s d h
  dsimp only at t
  rw [build_ok,← t,valid_ok]
  symm
  rw [Panel.stepOK,Bool.and_eq_left_iff_imp]
  intro _
  apply decide_eq_true
  intro i
  rw [panel_input,initial]
  exact ⟨le_rfl,fun _ => rfl⟩

structure Trail where
  ps : List Panel
  y : Fast.Bundle
  ok : Bool

def traceOf (s : System) (x : PMVec) (ps : List Panel) : Trail :=
  ⟨ps,Fast.compress (run s x ps).1,(run s x ps).2⟩

def takeStep (s : System) (q : Trail) (h : Terms) : Trail :=
  let b := storeVec q.y.span
  let r := build s q.y.x b.get h
  ⟨r.1::q.ps,q.y.next r.1,q.ok && valid s r.1 r.2⟩

theorem take_ok (s : System) (X : PMVec) (ps : List Panel) (h : Terms) :
    takeStep s (traceOf s X ps) h = traceOf s X (Build.panel s (run s X ps).1 h::ps) := by
  have x (a : Family) : (Fast.compress a).x = a.x := rfl
  have v (d : Family) : valid s (Build.panel s d h) (build s d.x d.span h).2 =
      (Build.panel s d h).stepOK d s := (congrArg (fun p => valid s p (build s d.x d.span h).2)
        (build_ok s d h).symm).trans (step_ok s d h)
  simp only [takeStep,traceOf,stored,Fast.Bundle.span_ok,x,build_ok,v,Fast.Bundle.next_ok,run]

def launch (X : PMVec) : Trail := ⟨[],Fast.Bundle.source X,true⟩

theorem launch_ok (s : System) (X : PMVec) : launch X = traceOf s X [] := by
  simp only [launch,Fast.Bundle.source_ok,traceOf,run]

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The one-pass verifier and the original proposal run in lockstep for the same clock, including the final signed time correction. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

structure Linked (s : System) (X : PMVec) (q : Trail) (a : List Panel × Family) : Prop where
  state : a.2 = (run s X a.1).1
  data : q = traceOf s X a.1

namespace Linked
variable {s : System} {X : PMVec} {q : Trail} {a : List Panel × Family}

theorem first (s : System) (X : PMVec) : Linked s X (launch X) ([],Family.initial X) :=
  ⟨rfl,launch_ok s X⟩

theorem at_state (h : Linked s X q a) : q.y = Fast.compress a.2 := by
  rw [h.data,h.state]
  rfl

theorem exact_state (h : Linked s X q a) : q.y.x = a.2.x := by
  rw [h.at_state]
  rfl

theorem step (h : Linked s X q a) (l : Terms) :
    Linked s X (takeStep s q l) (Build.advance s a l) := by
  constructor
  · simp only [Build.advance,run,h.state]
  · simp only [h.data,take_ok,Build.advance,h.state]

theorem finish (h : Linked s X q a) (big : Bool) :
    Fast.finish s big q.ps q.y = Build.finish s big a.1 a.2 := by
  rw [h.at_state,Fast.finish_ok,h.data]
  rfl

theorem replay (h : Linked s X q a) (big : Bool) :
    q = traceOf s X (Build.finish s big a.1 a.2).ps := h.data

end Linked

def march (s : System) (X : PMVec) (dt a : ℤ) : ℕ → Trail
  | 0 => launch X
  | j+1 =>
    let q := march s X dt a j
    takeStep s q (Fast.focus s q.y.x dt a).get

theorem march_ok (s : System) (X : PMVec) (dt a : ℤ) (n : ℕ) :
    Linked s X (march s X dt a n) (Build.evolve s dt a (Family.initial X) n) := by
  induction n with
  | zero => exact Linked.first _ _
  | succ n ih =>
    rw [march,Build.evolve,Fast.focus_ok,ih.exact_state]
    exact ih.step _

def complete (s : System) (X : PMVec) (dt a : ℤ) (n : ℕ) : Trail :=
  let q := march s X dt a n
  takeStep s q (Fast.shiftTime s q.y.x).get

def separate (s : System) (X : PMVec) (dt a : ℤ) (n : ℕ) :=
  let q := Build.evolve s dt a (Family.initial X) n
  Build.advance s q (Build.shiftTime s q.2.x)

theorem complete_ok (s : System) (X : PMVec) (dt a : ℤ) (n : ℕ) :
    Linked s X (complete s X dt a n) (separate s X dt a n) := by
  have t := march_ok s X dt a n
  simp only [complete,Fast.shiftTime_ok,t.exact_state,separate]
  exact t.step _

def result (s : System) (X : PMVec) (big : Bool) (dt a : ℤ) (n : ℕ) :=
  let q := complete s X dt a n
  (Fast.finish s big q.ps q.y, q)

def request (s : System) (X : PMVec) (big : Bool) (dt a : ℤ) (n : ℕ) :=
  let q := separate s X dt a n
  Build.finish s big q.1 q.2

theorem result_ok (s : System) (X : PMVec) (big : Bool) (dt a : ℤ) (n : ℕ) :
    result s X big dt a n =
      (request s X big dt a n, traceOf s X (request s X big dt a n).ps) := by
  have t := complete_ok s X dt a n
  exact Prod.ext (t.finish big) (t.replay big)

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Return the proposal and its test result together. No proposed coefficient from outside Lean enters the function. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

def display (C : Cell) (k : Kind) (big : Bool) (v : Proposal) (q : Trail) : Fast.Result :=
  let s := Fast.freeze (System.qFromBox C k big)
  let x := storeVec (qFirst C k big)
  let ts := q.ps.map Panel.h
  let c := Fast.stamps ts
  let t : Trip := ⟨ts,⟨c.1,v.r⟩,q.y.stop.get,v.w⟩
  let y := storeVec (t.qOut C k big)
  let b := interior C && System.qCheck C k big && allOK x.get &&
    c.2 && Fast.clockPositive t.T &&
    s.qReady t.X && (s.qTerminal t.X t.w).correction t.T.r &&
    allOK y.get && !q.ps.isEmpty && q.ok
  ⟨t,b,reading y.get⟩

theorem display_ok (C : Cell) (k : Kind) (big : Bool) (v : Proposal) :
    display C k big v (traceOf (System.fromBox C k big) (raw (first C k big)) v.ps) =
      Fast.review v C k big := by
  simp only [display,traceOf,Fast.review,Fast.replay_ok,Fast.freeze_ok,System.qFromBox_ok,
    stored,qFirst_ok]

def cache (X : PMVec) := storeVec (fun i => Fast.entry (X i))

theorem cache_ok (X : PMVec) : (cache X).get = X := by
  simp only [cache,stored,Fast.entry_ok]

def generate (C : Cell) (k : Kind) (big : Bool) : Proposal × Trail :=
  let s := Fast.freeze (System.qFromBox C k big)
  let x := cache (raw (qFirst C k big))
  let d := Family.initial x.get
  let b := inputs big C 0
  let z := inputs big C 1
  let T := Fast.predict s d.x k ((qEqQ b).out.a 0)
  let n := (larger (12*T) scale).toNat
  let a := Build.gain k (b.out.a 0) (z.out.a 0)
  result s x.get big (T/n) a n

theorem generate_ok (C : Cell) (k : Kind) (big : Bool) :
    generate C k big = (Build.generate C k big,
      traceOf (System.fromBox C k big) (raw (first C k big)) (Build.generate C k big).ps) := by
  simp only [generate,Build.generate,Fast.freeze_ok,System.qFromBox_ok,cache_ok,qFirst_ok,
    Fast.predict_ok,qEqQ_ok,result_ok,request,separate,Build.freeze_eq,Fast.cache_ok]

def evaluate (C : Cell) (k : Kind) (big : Bool) : Proposal × Fast.Result :=
  let p := generate C k big
  (p.1,display C k big p.1 p.2)

theorem evaluate_ok (C : Cell) (k : Kind) (big : Bool) :
    evaluate C k big = (Build.generate C k big, Fast.returned C k big) := by
  simp only [evaluate,generate_ok,display_ok,Fast.returned,Fast.generate_ok]

theorem works (C : Cell) (k : Kind) (big : Bool) :
    (evaluate C k big).2.ok = (Build.generate C k big).works C k big := by
  simp only [evaluate_ok,Fast.returned_ok]

def core (d : Record) :=
  let f := small d.cell
  let r := evaluate d.cell (peakKind f) true
  Fast.core d r.1 f r.2

theorem core_ok : core = inspectCore Build.generate := by
  funext d
  simp only [core,evaluate_ok,Fast.returned,Fast.generate_ok,Fast.core_ok,inspectCore]

theorem outer (C : Cell) (k : Kind) (u : Envelope) :
    Fast.fits (evaluate C k false).2 u = (Build.generate C k false).delivers C k u := by
  simp only [evaluate_ok,Fast.returned_ok,Fast.fits,Proposal.delivers]

theorem entry (C : Cell) (k : Kind) (T : List Envelope) :
    (T.any fun u => starts u C && Fast.fits (evaluate C k false).2 u) =
      (Build.generate C k false).enters C k T := by
  simp only [outer,Proposal.enters]

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.coeff_congr
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.same
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.extended
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.agree
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.zero
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.table_X
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.table_cost
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.confirm_next
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.table_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.table_correct
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.balance_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.build_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.panel_paid
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.panel_input
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.valid_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.step_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.take_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.launch_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.Linked.step
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.march_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.complete_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.result_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.display_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.generate_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.evaluate_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.works
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.core_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.outer
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.entry
```

### File `results/AASGuard.lean`

```lean
/-
Materialize the values used repeatedly by the final slope bound.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The integer test is unchanged.
-/
import AASSingle

set_option format.width 180

/-! Share all four components of the boundary data before testing the negative-slope guard on a contracting box. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace SinglePass

def forceAmp (a : Amplitude) : Amplitude :=
  let b := storeVec a.p.base
  let x := storeVec a.x
  let v := storeVec a.v
  let w := storeVec a.w
  ⟨{a.p with base:=b.get},x.get,v.get,a.s,w.get⟩

theorem forceAmp_ok (a : Amplitude) : forceAmp a = a := by
  simp only [forceAmp,stored]

def protectedCore (d : Record) (v : Proposal) (f : Bool) (x : Fast.Result) :=
  let C := d.cell
  let k := peakKind f
  let t := x.trip
  let s := Fast.freeze (System.qFromBox C k true)
  let w := storeVec v.guardW
  let y := cache t.last
  x.ok && qDomainTest C f t.T.r t.X t.w && equalPM t.T d.time &&
    compareOutputs x.out d.out && s.qReady y.get &&
    (forceAmp (s.qTerminal y.get w.get)).guard (Grid.larger Grid.scale 500)

theorem protectedCore_ok (d : Record) (v : Proposal) (f : Bool) (x : Fast.Result) :
    protectedCore d v f x = Fast.core d v f x := by
  simp only [protectedCore,Fast.core,stored,cache_ok,forceAmp_ok]

theorem evaluates_core (d : Record) :
    let f := small d.cell
    let r := evaluate d.cell (peakKind f) true
    protectedCore d r.1 f r.2 = inspectCore Build.generate d := by
  dsimp only
  rw [protectedCore_ok,← core_ok]
  rfl

end SinglePass

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.forceAmp_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.protectedCore_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.SinglePass.evaluates_core
```

### File `results/AASBoundary.lean`

```lean
/-
Separate the integration steps from all other arithmetic.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The frame for a cell contains only its schedule, uncorrected final models,
and the proposed radius for correcting the time. The transport premise
can for example be instantiated with IntegerRun and its proof of soundness.
-/
import AASGuard

set_option format.width 180

/-! Separate each numerical transport from every calculation before and after it. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

/-- A proposed sequence of signed time increments in reverse order,
the uncorrected final models and a proposed clock error.
The enclosure at the final time is a separate obligation. -/
structure Frame where
  ts : List Terms
  X : PMVec
  r : ℤ

namespace Frame
open SinglePass

def speed (s : System) (X : PMVec) (r : ℤ) : ZVec :=
  let a := forceAmp (s.qTerminal X 0)
  (storeVec (Fast.tube a r).w).get

def trip (q : Frame) (C : Cell) (k : Kind) (big : Bool) : Trip :=
  let s := Fast.freeze (System.qFromBox C k big)
  ⟨q.ts,⟨(clockRun q.ts).1,q.r⟩,q.X,speed s q.X q.r⟩

def evaluate (q : Frame) (C : Cell) (k : Kind) (big : Bool) : Fast.Result :=
  let s := Fast.freeze (System.qFromBox C k big)
  let x := storeVec (qFirst C k big)
  let c := Fast.stamps q.ts
  let w := speed s q.X q.r
  let t : Trip := ⟨q.ts,⟨c.1,q.r⟩,q.X,w⟩
  let y := storeVec (t.qOut C k big)
  let b := interior C && System.qCheck C k big && allOK x.get &&
    c.2 && Fast.clockPositive t.T && s.qReady t.X &&
    (forceAmp (s.qTerminal t.X w)).correction q.r && allOK y.get
  ⟨t,b,reading y.get⟩

def valid (t : Trip) (C : Cell) (k : Kind) (big : Bool) :=
  interior C && System.check C k big && allOK (first C k big) &&
    (clockRun t.ts).2 && Fast.clockPositive t.T &&
    (System.fromBox C k big).ready t.X && (t.amp C k big).correction t.T.r &&
    allOK (t.out C k big)

theorem eq (q : Frame) (C : Cell) (k : Kind) (big : Bool) :
    q.evaluate C k big =
      let t := q.trip C k big
      Fast.Result.mk t (valid t C k big) (reading (t.out C k big)) := by
  simp only [evaluate,trip,Fast.stamps_ok,stored,forceAmp_ok,Trip.qOut_ok,
    System.qCheck_ok,qFirst_ok,Fast.freeze_ok,System.qFromBox_ok,System.qReady_ok,
    System.qTerminal_ok,valid,Trip.amp]

variable {q : Frame} {C : Cell} {k : Kind} {big : Bool} {L : Link}

theorem tests (h : valid (q.trip C k big) C k big = true) :
    (q.trip C k big).Tests C k big := by
  simp only [valid,Bool.and_eq_true,Fast.clockPositive,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨a,b⟩,c⟩,d⟩,e⟩,f⟩,g⟩,j⟩ := h
  exact ⟨a,b,c,ticks_ok d,e,f,g,j⟩

theorem delivered {u : Envelope} (r : L (q.trip C k false) C k false)
    (h : Fast.fits (q.evaluate C k false) u = true) : Sent L C k u := by
  simp only [eq,Fast.fits,Bool.and_eq_true] at h
  exact ⟨_,tests h.1,r,h.2⟩

theorem entered {T : List Envelope} (r : L (q.trip C k false) C k false)
    (h : (T.any fun u => starts u C && Fast.fits (q.evaluate C k false) u) = true) :
    Enter L C k T := by
  obtain ⟨u,h,s⟩ := List.any_eq_true.mp h
  obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp s
  exact ⟨u,h,a,delivered r b⟩

def accept (d : Record) (f : Bool) (x : Fast.Result) :=
  let s := Fast.freeze (System.qFromBox d.cell (peakKind f) true)
  let w := speed s (cache x.trip.last).get (larger scale 500)
  protectedCore d ⟨[],x.trip.T.r,x.trip.w,w⟩ f x

theorem accepted {d : Record} {f : Bool}
    (r : L (q.trip d.cell (peakKind f) true) d.cell (peakKind f) true)
    (h : accept d f (q.evaluate d.cell (peakKind f) true) = true) : InnerRun L d := by
  simp only [accept,eq,protectedCore_ok,Fast.core,Bool.and_eq_true,Fast.freeze_ok,System.qFromBox_ok,
    qDomainTest_ok,System.qReady_ok,System.qTerminal_ok] at h
  obtain ⟨⟨⟨⟨⟨w,m⟩,t⟩,e⟩,a⟩,g⟩ := h
  exact ⟨_,f,tests w,r,⟨m,samePM t,compareOK e,a,_,_,g⟩⟩

end Frame

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! The full list of retained leaves and the tests that can be run separately from the step transports. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

open Plans

def leaves : Tree → Cell → List Cell
  | .flow, C => [C]
  | .skip _, _ => []
  | .split i l r, C => leaves l (fork C i).1 ++ leaves r (fork C i).2

theorem mem_leaves {u C : Cell} {T : Tree} :
    u ∈ leaves T C ↔ Tree.includes u T C := by
  induction T generalizing C with
  | flow => simp [leaves, Tree.includes]
  | skip _ => simp [leaves, Tree.includes]
  | split i l r a b => simp only [leaves,Tree.includes,List.mem_append,a,b]

inductive Request where
  | inner (d : Record)
  | send (C : Cell) (u : Envelope)
  | minimum (C : Cell)
  | rise (C : Cell)

namespace Request

def passed (q : Frame) : Request → Bool
  | .inner d => Frame.accept d (small d.cell) (q.evaluate d.cell (peakKind (small d.cell)) true)
  | .send C u => Fast.fits (q.evaluate C (peakKind (small C)) false) u
  | .minimum C =>
    let x := q.evaluate C .minimum false
    minima.any fun u => starts u C && Fast.fits x u
  | .rise C =>
    let x := q.evaluate C .up false
    upwardLimits.any fun u => starts u C && Fast.fits x u

def journey (L : Link) (q : Frame) (C : Cell) (k : Kind) (big : Bool) :=
  L (q.trip C k big) C k big

def transport (L : Link) (q : Frame) : Request → Prop
  | .inner d => journey L q d.cell (peakKind (small d.cell)) true
  | .send C _ => journey L q C (peakKind (small C)) false
  | .minimum C => journey L q C .minimum false
  | .rise C => journey L q C .up false

def band (r : Row) : List Request :=
  (leaves (below r) (rootAt r (lowStrip r))).map (fun c => send c (belowLimit r)) ++
  (leaves (above r) (rootAt r (highStrip r))).map (fun c => send c (aboveLimit r))

def transfer (j : Job) : List Request :=
  (leaves j.plan j.root).map (fun c => send c (transferLimit j))

def outer : List Request :=
  (leaves trough troughRoot).map minimum ++ (leaves upward upwardRoot).map rise ++
    jobs.flatMap transfer ++ rows.flatMap band

def all (t : Collection) : List Request :=
  outer ++ t.flatMap (fun d => d.2.map inner)

def validate (G : Request → Frame) (t : Collection) :=
  (all t).all fun u => passed (G u) u

def transported (L : Link) (G : Request → Frame) (t : Collection) :=
  ∀ u ∈ all t, transport L (G u) u

theorem fulfilled {t : Collection} {L : Link} {G : Request → Frame}
    (m : transported L G t) (v : validate G t = true) : Ledger L t := by
  have work (u) (h : u ∈ all t) := And.intro (m u h) (List.all_eq_true.mp v u h)
  have out (u) (h : u ∈ outer) := work u (List.mem_append_left _ h)
  have deliver (C : Cell) (x : Envelope) (h : send C x ∈ outer) :
      ∃ f, Sent L C (peakKind f) x := by
    obtain ⟨p,q⟩ := out _ h
    exact ⟨small C,Frame.delivered (q:=G (send C x)) p q⟩
  refine ⟨?_,?_,?_,?_,?_,?_⟩
  · intro C h
    have d : minimum C ∈ outer :=
      List.mem_append_left _ (List.mem_append_left _ (List.mem_append_left _
        (List.mem_map.mpr ⟨C,mem_leaves.mpr h,rfl⟩)))
    obtain ⟨p,q⟩ := out _ d
    exact Frame.entered (q:=G (minimum C)) p q
  · intro C h
    have d : rise C ∈ outer :=
      List.mem_append_left _ (List.mem_append_left _ (List.mem_append_right _
        (List.mem_map.mpr ⟨C,mem_leaves.mpr h,rfl⟩)))
    obtain ⟨p,q⟩ := out _ d
    exact Frame.entered (q:=G (rise C)) p q
  · intro j hj C h
    exact deliver C _ (List.mem_append_left _ (List.mem_append_right _
      (List.mem_flatMap.mpr ⟨j,hj,List.mem_map.mpr ⟨C,mem_leaves.mpr h,rfl⟩⟩)))
  · intro r hr C h
    exact deliver C _ (List.mem_append_right _ (List.mem_flatMap.mpr ⟨r,hr,
      List.mem_append_left _ (List.mem_map.mpr ⟨C,mem_leaves.mpr h,rfl⟩)⟩))
  · intro r hr C h
    exact deliver C _ (List.mem_append_right _ (List.mem_flatMap.mpr ⟨r,hr,
      List.mem_append_right _ (List.mem_map.mpr ⟨C,mem_leaves.mpr h,rfl⟩)⟩))
  · intro d u x e
    have a : inner x ∈ all t := List.mem_append_right _
      (List.mem_flatMap.mpr ⟨d,u,List.mem_map.mpr ⟨x,e,rfl⟩⟩)
    obtain ⟨p,q⟩ := work _ a
    exact Frame.accepted (q:=G (inner x)) (f:=small x.cell) p q

end Request

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture Exclusion.FinalCheck
open Peak.Exclusion.FinalCheck.Checks
theorem wide_of_frames {G : Request → Checks.Frame} {L : Link} (h : Sound L)
    (m : Request.transported L G Data.exports) (v : Request.validate G Data.exports = true) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_of_ledger h (Request.fulfilled m v)
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Peak.wide_of_frames
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Frame.eq
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Frame.tests
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Frame.delivered
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Frame.entered
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Frame.accepted
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.mem_leaves
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.Request.fulfilled
```

### File `results/AASStream.lean`

```lean
/-
An equivalent implementation of Request.passed with shared intermediates.
By @0thomas with Codex (GPT-6). Supplements desk #18088.
The display includes the input models and chart coefficients and all
output models for direct comparison with both integer verifiers.
-/
import AASBoundary

set_option format.width 180

/-! Eagerly construct the four fields together and compute the final matrix just once. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace StreamCheck
open SinglePass

structure FourBlocks where
  get : BVec
  count : ℕ

def peakInput4 (f : Bool) (b a s t : Block) : FourBlocks :=
  let Z := qZBranch b a s
  let W := qWBranch b a t
  let Y := qYBranch b a
  let d := qDenBranch b a W
  if f then
    let u := (((qWeight_d b).add (Y.fmul Z)).sub (Block.scalar gD ((qEqP b).fmul W))).fdiv d
    FourBlocks.mk ![u,uni,Z,W] 4
  else
    let A := (qEqQ b).add (a.fmul Z)
    let B := (qEqV b).add (a.fmul W)
    FourBlocks.mk ![(((fieldD.add A).fmul Y).fdiv d),Y,A,B] 4

def bottomInput4 (b r s t : Block) : FourBlocks :=
  let a := qEqA b r
  let l := (qEqV b).sub a
  let z := s.sub uni
  let w := (t.fmul l).sub uni
  let x := (uni.sub ((qEqH b).fdiv l)).fmul z
  let y := ((uni.sub b).fmul (qWeight_d b)).fdiv l
  let g := Block.scalar gD ((qEqP b).fmul t)
  let d := Block.scalar gD (uni.add (a.fmul t))
  FourBlocks.mk ![((x.sub y).sub g).fdiv d,Block.ofDisc oneD.neg,z,w] 4

def initial (k : Kind) (z : BVec) : FourBlocks :=
  match k with
  | .plain => peakInput4 false (z 0) (z 1) (z 2) (z 3)
  | .scaled => peakInput4 true (z 0) (z 1) (z 2) (z 3)
  | .minimum => bottomInput4 (z 0) (z 1) (z 2) (z 3)
  | .up => FourBlocks.mk ![z 1,eighth,z 2,(eighth.add (qEqH (z 0))).fmul (z 3)] 4

theorem initial_ok (k : Kind) (z : BVec) : (initial k z).get = qStartBlocks k z := by
  cases k <;> rfl

def plain4 (skip : Bool) (b r : Block) (x : BVec) : FourBlocks :=
  let a := (x 1).sub (qEqQ b)
  let y := a.finv
  let s := ((x 1).sub (x 2)).fmul y
  let v := (x 1).add (qEqH b)
  let t := ((v.sub (x 3)).fmul y).fdiv v
  FourBlocks.mk ![if skip then a else a.fdiv r,a,s.sub (qProfileS b a),t.sub (qProfileT b a)] 4

def centered4 (b m : Block) (x : BVec) : FourBlocks :=
  let a := m.fmul (x 1)
  let y := (x 1).finv
  let s := ((x 1).sub (x 2)).fmul y
  let t := (((x 1).sub (x 3)).fmul y).fdiv ((qEqV b).add a)
  FourBlocks.mk ![x 1,a,s.sub (qProfileS b a),t.sub (qProfileT b a)] 4

def output (k : Kind) (z x : BVec) : FourBlocks :=
  match k with
  | .plain => plain4 false (z 0) (z 1) x
  | .scaled => centered4 (z 0) (z 1) x
  | .minimum => centered4 (z 0) (qEqA (z 0) (z 1)) x
  | .up => plain4 true (z 0) (z 1) x

theorem output_ok (k : Kind) (z x : BVec) : (output k z x).get = qExitBlocks k z x := by
  cases k <;> rfl

def eval4 (a : System) (x : BVec) : FourBlocks :=
  let y := storeVec (a.qPhy x)
  let v := if a.centered then nilB else x 0
  FourBlocks.mk ![v.sub ((y.get 0).fmul (System.sum x)),
    ((Block.scalar gD (((y.get 3).fmul (x 0)).add ((a.center 0).fmul (x 3)))).sub
        ((fieldD.add (y.get 2)).fmul (x 1))).sub ((a.center 1).fmul (x 2)),
    Block.scalar eD ((x 1).sub (x 2)),Block.scalar fD (((x 1).sub (x 3)).add a.shiftB)] 4

theorem eval4_ok (a : System) (x : BVec) : (eval4 a x).get = a.qEval x := by
  simp only [eval4,System.qEval,stored]

def terminal (a : System) (X : PMVec) : Amplitude × Bool :=
  let v := eval4 a (liftPM X)
  let d := a.qSlope (liftPM X) v.get
  let r : Amplitude := ⟨a.params,bounds X,bounds (raw v.get),d.out.enclosure,0⟩
  (forceAmp r,allOK v.get && d.ok)

theorem terminal_ok (a : System) (X : PMVec) :
    terminal a X = (a.qTerminal X 0,a.qReady X) := by
  simp only [terminal,forceAmp_ok,eval4_ok,System.qTerminal,System.qReady,stored]

def cost (a : Amplitude) (r : ℤ) :=
  let A := storeMat (around a.p a.x r a.w)
  let v := storeVec (costs A.get a.w)
  let w := storeVec (widen a.v r v.get)
  (drift a.p A.get w.get).cap

theorem cost_ok (a : Amplitude) (r : ℤ) : cost a r = a.jerk r := by
  simp only [cost,storedMat,stored,Amplitude.jerk,jerkBound,accBound]

def correction (a : Amplitude) (r : ℤ) :=
  let d := cost a r
  let m := steep a.s - up r d
  tubeTest a.p a.x a.v r a.w &&
    decide (0 < steep a.s ∧ 0 ≤ d ∧ 0 ≤ (a.v 1).cap ∧
      0 < m ∧ (a.v 1).cap < down m r)

theorem correction_ok (a : Amplitude) (r : ℤ) :
    correction a r = a.correction r := by
  simp only [correction,cost_ok,Amplitude.correction,Amplitude.margin,Amplitude.change]
  rfl

end StreamCheck

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

/-! Combine the input, clock, terminal and readout calculations. The equality covers unsuccessful cases as well. -/
namespace AGlob.Basin.Peak.Exclusion.FinalCheck
open Set Comparison
open Grid (Model Index Terms E value)
set_option maxHeartbeats 3200000
set_option maxRecDepth 8192

namespace Checks
open Grid (Disc scale larger smaller up down quotient ratioUp)

namespace StreamCheck
open SinglePass

structure Display where
  system : System
  start : BVec
  result : Fast.Result

def render (q : Frame) (C : Cell) (k : Kind) (big : Bool) : Display :=
  let s := Fast.freeze (System.qFromBox C k big)
  let z := storeVec (inputs big C)
  let x := initial k z.get
  let c := Fast.stamps q.ts
  let a := terminal s q.X
  let w := storeVec (Fast.tube a.1 q.r).w
  let t : Trip := ⟨q.ts,⟨c.1,q.r⟩,q.X,w.get⟩
  let v := cache t.last
  let y := output k z.get (liftPM v.get)
  let b := interior C && System.qCheck C k big && allOK x.get &&
    c.2 && Fast.clockPositive t.T && a.2 &&
    correction {a.1 with w:=w.get} q.r && allOK y.get
  ⟨s,x.get,⟨t,b,reading y.get⟩⟩

theorem adjust (s : System) (X : PMVec) (w : ZVec) :
    {s.qTerminal X 0 with w:=w} = s.qTerminal X w := rfl

theorem render_ok (q : Frame) (C : Cell) (k : Kind) (big : Bool) :
    render q C k big =
      ⟨System.fromBox C k big,first C k big,q.evaluate C k big⟩ := by
  simp only [render,Frame.evaluate,Frame.speed,stored,initial_ok,output_ok,
    correction_ok,terminal_ok,forceAmp_ok,cache_ok,Fast.freeze_ok,System.qFromBox_ok,
    Trip.qOut,qFirst,first,qStartBlocks_ok,adjust]

def showOne (q : Frame) (u : Request) : Display × Bool :=
  match u with
  | .inner d =>
    let f := small d.cell
    let x := render q d.cell (peakKind f) true
    (x,Frame.accept d f x.result)
  | .send C a =>
    let x := render q C (peakKind (small C)) false
    (x,Fast.fits x.result a)
  | .minimum C =>
    let x := render q C .minimum false
    (x,minima.any fun a => starts a C && Fast.fits x.result a)
  | .rise C =>
    let x := render q C .up false
    (x,upwardLimits.any fun a => starts a C && Fast.fits x.result a)

theorem showOne_ok (q : Frame) (u : Request) :
    (showOne q u).2 = Request.passed q u := by
  cases u <;> simp only [showOne,render_ok,Request.passed]

end StreamCheck

end Checks

end AGlob.Basin.Peak.Exclusion.FinalCheck

#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.initial_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.output_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.eval4_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.terminal_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.cost_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.correction_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.render_ok
#print axioms AGlob.Basin.Peak.Exclusion.FinalCheck.Checks.StreamCheck.showOne_ok
```

### File `logs/dyad2.sha256`

```text
f008a5ba0300f1f259c0505e121304f10848d74fb0bb8ec3a873dcf5ebc17bc8  cert/check.cpp
7d2d1e10e293f358cea89c99d16f2a65e9298d347a5122043396884911b8557a  cert/check.py
f2273c64a545b59fdd65a202ba4f6f4a82ce3252e6f291c0c2d0c7c288064322  cert/comparison.hpp
2990fab780dc89d08f59440d03525d9c0791d874f993876de8b9c74092fb12bd  cert/event.hpp
6204a83dee7d803eded7cd01752d69fe8294eb1565a4e33ed096e915ffa70cce  cert/field.hpp
e1a141f4b2f2049e9d033affe8de1f952b6b6f1a2af6954eb4bc41ba8a442fdb  cert/flow.hpp
98a12a06b2061a2dc4d307da285470552bc4acdc990c55fa7e2bd9d5c40c4533  cert/grid.hpp
243f565ce92a1980bbf640fa5bcf86750e61d2dddbf69fe546eb7cc0c232acc2  cert/partitions.txt
e8120dc8f96f4fd83a08f0045dbe2442ba8665e5f8d05178f31dcbea585462ea  cert/replay.sh
4f0f3439ee04e96dd0893131f9ccada681516ba53a0c41b011341db17cfcbe1a  cert/test.cpp
fc49bc50d3b78eb9efed96e148099c92f77cde2de1b78e41747d4ab9a61cc4d1  cert/test.py
74240cc97dfa6c4a81868c0f6603985a0ebb4186cbe0f5b553c0e52926c44def  results/AASBoxes.lean
```

### File `verification/reference.json`

```json
{
  "direct": "430d2b72f4287949e28ab54e32c7cf95872ad043ec9b5a114adeb2b938b45cd1",
  "frames": "7d76975d874b9a19fc72a261a8a5b37c30ff26aa97ca7b8ead1bba0636068bd2",
  "limits": "14da2b1048a1dcdbf75d3f07596b3885a60dd323783d6619322a9cff6170a98b",
  "primary": "cfe63f3b53125b6d29d0dd48f7307cfc25a720e2ee9f5ecea7d3382bb2c5f045",
  "requests": "829e50928952f5757cb1069e2c78e5997fe4b8481701f0d51e9b21ba0b27a39a",
  "schedules": "a3db0af9aefcc17dbfd68956e2e6613f24e6d42c91dcc3bb83f477a048f46f26",
  "second": "65e9467328a7ab20d9d8db5474d2f2057e495825cf3e8bdb3065657cd5ec92c4",
  "transport": "60a8df53f2fa322e8b1189a6134c798bb3eb7aeb91745581a43855e94a828ff6"
}
```

### File `verification/replays.py`

```python
"""Check a recorded set of transcripts or compare a new run to the reference.

Only canonicalized numerical records enter the digests. Machine paths and
execution order are discarded. No conclusions are drawn from a hash unless
the expected group, cell and step counts also hold.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
if not __debug__:raise RuntimeError('Enable assertions.')

root=Path(__file__).resolve().parents[1]
def rows(p):
    return [json.loads(l) for l in p.read_text().splitlines() if l.startswith('{')]
def digest(x):
    return sha256((json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()).hexdigest()
def signature(folder,stage):
    x=rows(folder/'dyad2.log')
    assert len(x)==115
    base={(t['group'],t['index']):(t['flow'],t['steps']) for t in x}
    assert len(base)==115
    assert sum(c for c,n in base.values())==30406
    assert sum(n for c,n in base.values())==1911518
    data={'primary':digest(x)}
    if stage=='primary':return data
    table=json.loads((folder/'extrema.json').read_text())
    assert len(table)==103 and sum(q[3] for q in table)==29821
    data['limits']=digest(table)
    if stage=='limits':return data
    for name,file in [('second','second-replay'),('transport','transport'),('frames','frames')]:
        t=folder/(file+'.log')
        q=rows(t)
        assert len(q)==len(base)
        for u in q:
            assert re.fullmatch('[0-9a-f]{64}',u['digest'])
            if name=='second':
                assert (u['flow'],u['steps'])==base[u['group'],u['index']]
                assert u['tighter']==4*u['flow'] and u['room']>0
                assert u['guard']>0 if u['group']==0 else u['guard']==0
            else:
                assert (u['cells'],u['steps'])==base[u['group'],u['job']]
                if name=='transport':
                    assert u['wider']==u['maxExcess']==0
                    assert u['tighter']==4*u['steps'] and u['tighterEnd']==4*u['cells']
        assert [(u['group'],u['index' if name=='second' else 'job']) for u in q]==sorted(base)
        data[name]=digest(q)
        if name=='second':
            schedules=[line for line in t.read_text().splitlines()
                       if re.fullmatch(r'[0-4] \d+ \d+ \d+ [0-9a-f]{64}',line)]
            assert len(schedules)==115
            for line,key in zip(schedules,sorted(base),strict=True):
                g,j,c,n=map(int,line.split()[:4])
                assert (g,j)==key and (c,n)==base[key]
            data['schedules']=digest(schedules)
        if name=='frames':
            first=t.read_text().splitlines()[0]
            assert first.startswith('PASS 29,821 outer requests')
            data['requests']=first.split()[-1]
        if stage==name:return data
    def tag(d):return d['group'],d['job'],d['cell']
    combined=folder/'direct.log'
    if combined.exists():
        r=rows(combined)
    else:
        r=[d for f in ('core','outer','remaining') for d in rows(folder/f'native-{f}.log')]
    assert len(set(map(tag,r)))==len(r)==971
    assert sum(d['steps'] for d in r)==87384
    assert sum(d['group']==0 for d in r)==585
    for d in r:
        g,j,i=tag(d)
        assert 0<=i<base[g,j][0] and d['steps']>0
        assert d['scaled'] in (0,1) and d['side'] in (0,1)
        assert re.fullmatch('[0-9a-f]{64}',d['digest'])
    data['direct']=digest(sorted(r,key=tag))
    return data

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('logs',nargs='?',type=Path,default=root/'logs')
    a.add_argument('--stage',choices=['primary','limits','second','transport','frames','direct'],default='direct')
    a.add_argument('--print-only',action='store_true')
    args=a.parse_args()
    result=signature(args.logs,args.stage)
    if args.print_only:
        print(json.dumps(result,sort_keys=True,indent=2))
    else:
        expected=json.loads((root/'verification/reference.json').read_text())
        for k,v in result.items():
            assert v==expected[k],(k,v,expected[k])
            print('PASS',k,v)
```

### File `verification/audit.py`

```python
"""Check geometry, section coefficients, roots, overlaps and digests."""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import re
import runpy

if not __debug__:
    raise RuntimeError("Enable Python assertions.")
root = Path(__file__).resolve().parents[1]
def read(path):
    return (root/path).read_text(encoding="utf-8")


def verify_files(path):
    pairs = [line.split("  ", 1) for line in read(path).splitlines()]
    assert pairs and len(set(p for h,p in pairs)) == len(pairs)
    for expected, name in pairs:
        assert not Path(name).is_absolute() and ".." not in Path(name).parts
        assert sha256((root/name).read_bytes()).hexdigest() == expected, name
    print("Digests", path, len(pairs))


if (root/"SHA256SUMS").is_file():
    verify_files("SHA256SUMS")
verify_files("logs/dyad2.sha256")
boxes = read("results/AASBoxes.lean")

def section(start,stop):
    return boxes.split(start,1)[1].split(stop,1)[0]

# Check both numerical implementations of the section polynomials.
profile = section("def offS (","def Y (b : ℝ) (u : Coord)")
coeffs = [int(x) for line in profile.splitlines() if 'quad x' in line
          for x in re.findall(r"-?\d+",line.split("quad x",1)[1].split("/")[0])]
assert len(coeffs)==24
cpp = read("cert/field.hpp").split("table[2][4][3]=",1)[1].split(";",1)[0]
assert coeffs==list(map(int,re.findall(r"-?\d+",cpp)))
py = read("cert/check.py").split("u=profile([",1)[1].split("return (q+a)",1)[0]
assert coeffs==list(map(int,re.findall(r"-?\d+",py)))

# Rebuild the 41 bands and 5 entry rectangles using exact rationals.
scale = 10**12
def grid(x):
    v = Fraction(x)*scale
    assert v.denominator==1
    return int(v)
records = re.findall("⟨([^⟩]+)⟩",section("def rows : List Row := [","]"))
rows = [tuple(grid(Fraction(int(n),d)) for n,d in zip(r.split(','),
         [10**8,10**8,10**5,10**5,10**6,10**6],strict=True)) for r in records]
assert len(rows)==41 and rows[0][0]==grid(".87899") and rows[-1][1]==scale
assert all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
entry = [tuple(map(grid, re.findall(r"\d+(?:\.\d+)?", s.replace('u.1','u').replace('u.2','u'))))
         for s in section("def entry (","def stepSize").splitlines() if "offset" in s]
assert len(entry)==5 and all(len(r)==5 for r in entry)
assert entry[0][1]==0 and entry[-1][2]==grid("7.25")
for a,b in zip(entry,entry[1:]):
    assert a[2]==b[1] and a[0]<b[0] and a[3]>=b[3] and a[4]>=b[4]
# Compare to the actual driver's input plan, before any ODE computations.
driver=runpy.run_path(str(root/'cert/check.py'))
plan=driver['PLAN']
assert list(rows)==driver['BANDS']
assert [r[:1]+r[2:] for r in entry]==driver['ENTRY']
assert len(plan)==115
def case(g,j):
    return [(v,s,t) for _,v,s,t in plan[g,j]]
for j,(lo,hi,l,h,s,t) in enumerate(rows):
    def item(a,b):
        return ((lo,hi,a,b,-s,s,-t,t),s,t)
    assert case(0,j)==[item(l,h)]
    assert case(1,j)==[item(0,l),item(h,grid('7.25'))]
    for base,a,b,ds,dt in entry:
        if hi<=base or (ds<=s and dt<=t):
            continue
        required=(a,b,-ds,ds,-dt,dt)
        assert any(p<=max(lo,base) and hi<=q and tuple(rest)==required and x<=s and y<=t
                   for k in range(14) for (p,q,*rest),x,y in case(2,k))
for i in range(10):
    front=(grid(".87899"),scale,i*scale//10,(i+1)*scale//10)
    assert case(3,i)==[(front+(0,grid("2.4"),0,grid(".3")),None,None)]
    if i:
        assert case(4,i)==[(front+(0,grid("1.4"),grid(".33"),scale),None,None)]
print("Section coefficients, rows and entry cover agree with the checker")

def visit(chars,box):
    token=next(chars)
    if token in ('e','f'):
        yield token,box
        return
    assert token in '0123'
    k=2*int(token)
    cut=(box[k]+box[k+1])//2
    assert box[k]<cut<box[k+1]
    left=box[:k+1]+(cut,)+box[k+2:]
    right=box[:k]+(cut,)+box[k+1:]
    yield from visit(chars,left)
    yield from visit(chars,right)

lines=read("logs/dyad2.log").splitlines()
assert lines[0].startswith("PASS: 32000")
assert lines[-1].startswith("PASS all 115 jobs.")
jobs=[json.loads(line) for line in lines[1:-1]]
assert [(r['group'],r['index']) for r in jobs]==sorted(plan)
trees=iter(read('cert/partitions.txt').splitlines())
for r in jobs:
    g,j=r['group'],r['index']
    leaves=[]
    for tree,box,_,_ in plan[g,j]:
        assert tree==next(trees)
        chars=iter(tree)
        pieces=list(visit(chars,box))
        assert next(chars,None) is None
        assert pieces==list(driver['leaves'](box,tree))
        leaves.extend(pieces)
    assert len(leaves)==r['flow']+r['excluded'] and r['failed']==0
    assert sum(k=='f' for k,b in leaves)==r['flow']
    if g<3:
        assert not r['excluded']
    if g==0:
        overlap=0
        for (_,a),(_,b) in combinations(leaves,2):
            if all(max(a[k],b[k])<=min(a[k+1],b[k+1]) for k in (0,2,4,6)):
                assert max(a[0],b[0])<scale
                overlap+=1
        assert overlap==r['overlaps']
        assert r['derivative']<999999000000000 and r['corner']<1910000000000
    elif g==1:
        assert r['progress']>50000000
assert next(trees,None) is None
for name,target in [('steps',1911518),('flow',30406),('excluded',6952),('overlaps',1273)]:
    assert sum(r.get(name,0) for r in jobs)==target
print("PASS 115 jobs, 156 roots, 37,358 leaves, 1,273 overlaps")

```

### File `verification/partitions.py`

```python
"""Cross-check the Lean midpoint trees against the integer driver's plan."""
from pathlib import Path
import re
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(__file__).resolve().parents[1]
src = runpy.run_path(str(root/'cert/check.py'))
plan = src['PLAN']
names = ('core','below','above')
raw = (root/"results/AASLocalTests.lean").read_text()
for i,code in enumerate(['beta','amp','s','t']):
    assert f'def S{i} := Tree.split .{code}\n' in raw
for i in range(10):
    assert f'def X{i} := Tree.skip {i}\n' in raw
assert 'def F := Tree.flow\n' in raw
assert 'def mid (x : IB) := (x.l+x.h)/2000000000000*1000000000000' in raw
assert 'def raw (a b : ℤ) : IB := ⟨a*1000000000000,b*1000000000000⟩' in raw
def translate(name):
    key = f'def {name} : Tree := '
    assert raw.count(key)==1
    code=raw.split(key,1)[1].split('\n\n',1)[0].split('\ntheorem',1)[0]
    tokens=re.findall(r'F|X[0-9]|S[0-3]|[()]',code)
    assert ''.join(tokens)==''.join(code.split()),name
    tokens=iter(tokens)
    def parse():
        c=next(tokens)
        if c=='F':return 'f'
        if c[0]=='X':return 'e'
        assert c=='('
        sel=next(tokens)
        assert sel[0]=='S'
        value=sel[1]+parse()+parse()
        assert next(tokens)==')'
        return value
    out=parse()
    assert next(tokens,None) is None
    return out
jobs = raw.split('def jobs : List Job := [',1)[1].split(']',1)[0]
entries = re.findall(r'⟨(\d+),(\d+),⟨(\d+),(\d+),(\d+),(\d+)⟩,(\d+),(\d+),link(\d+)⟩',jobs)
assert len(entries)==14
total=kept=omitted=0
for (g,j),sub in plan.items():
    for side,(tree,box,s,t) in enumerate(sub):
        if g<2:
            name=names[g+side]+str(j)
            assert f'if r.left = {box[0]//10000} then {name} else\n' in raw
        elif g==2:
            name=f'link{j}'
            a,b,l,h,u,v,x,y,k=map(int,entries[j])
            assert (k,x,y)==(j,s,t) and (a,b,l,h,-u,u,-v,v)==box
        else:
            name=f't{g}_{j}'
            flag='true' if g==3 else 'false'
            assert f"Tree.checks {flag} {name} (cell {' '.join(map(str,box))}) = true" in raw
        assert translate(name)==tree,name
        kept+=tree.count('f')
        omitted+=tree.count('e')
        total+=1
assert (total,kept,omitted)==(156,30406,6952)
print("PASS the compact Lean source agrees on all",total,"root trees and every split or leaf.")
print("Retained",kept,"and excluded",omitted)
```

### File `verification/models.py`

```python
"""Recompute the polynomial outputs and check them against the recorded runs.

The default mode exports only the 585 contracting cells. --all exports the
full transcript, one JSON record per retained box. The binary must already
have been built. See the reproduction guide.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import runpy
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(__file__).resolve().parents[1]
src = runpy.run_path(str(root/'cert/check.py'))
plan = src['PLAN']
reports = [json.loads(line) for line in (root/'logs/dyad2.log').read_text().splitlines()[1:-1]]
assert [(r['group'],r['index']) for r in reports] == sorted(plan)

def collect(params):
    data,binary,folder = params
    i,j = data['group'],data['index']
    dg = sha256()
    proc = src['launch'](binary)
    count = steps = skips = 0
    target = folder/f'{i}-{j:02}.jsonl'
    try:
        with tempfile.NamedTemporaryFile('w',dir=folder,delete=False) as out:
            for side,(tree,box,_,_) in enumerate(plan[i,j]):
                for flag,leaf in src['leaves'](box,tree):
                    if flag == 'e':
                        skips += 1
                        continue
                    models,n = src['flight'](proc,i,leaf)
                    dg.update(repr((leaf,models,n)).encode('ascii'))
                    steps += n
                    count += 1
                    assert all(v==int(v) for v in leaf)
                    out.write(json.dumps([side,list(map(int,leaf)),models,n],separators=(',',':'))+'\n')
        proc.stdin.close()
        assert proc.stdout.read()=='' and proc.wait()==0
        assert (count,steps,skips) == (data['flow'],data['steps'],data['excluded'])
        assert dg.hexdigest()==data['model_digest'],(i,j,dg.hexdigest())
        Path(out.name).replace(target)
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
    return i,j,count,steps,dg.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('--binary',type=Path,default=root/'cert/check')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--all',action='store_true')
    a = parser.parse_args()
    a.folder.mkdir(parents=True,exist_ok=True)
    tasks = [(r,a.binary.resolve(),a.folder) for r in reports if a.all or r['group']==0]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        results = []
        for r in pool.map(collect,tasks):
            print(*r,flush=True)
            results.append(r)
    print("PASS",len(results),"jobs,",sum(r[2] for r in results),"boxes,",
          sum(r[3] for r in results),"steps. Every model digest agrees.")
if __name__ == '__main__':
    main()
```

### File `verification/records.py`

```python
"""Parse the 585 concrete records in the Lean code independently.

Run models.py first. This compares the exact inputs, radii, all 70
coefficients of each of the four output models and the per-job digests.
"""
from pathlib import Path
import argparse, re, runpy, json
from hashlib import sha256
if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(__file__).resolve().parents[1]
src = runpy.run_path(str(root/'cert/check.py'))
reports = [json.loads(v) for v in (root/'logs/dyad2.log').read_text().splitlines()[1:-1]]
args = argparse.ArgumentParser(description=__doc__)
args.add_argument('folder',type=Path)
opts = args.parse_args()
counter = 0
seen = set()
for file in sorted((root/'results').glob('AASRecords[0-7].lean')):
    text = file.read_text()
    for line in re.findall(r'def row[0-9]+ : Row := ⟨.*?⟩\n.*?(?=\n\ndef row|\n\nend AGlob)',text,re.S):
        head=line.splitlines()[0]
        j=int(re.search(r'def row(\d+) ',head)[1])
        assert j not in seen
        seen.add(j)
        row=tuple(int(x) for x in re.findall(r'\d+',head.split('⟨',1)[1]))
        denoms=[10**4,10**4,10**7,10**7,10**6,10**6]
        assert tuple(x*y for x,y in zip(row,denoms,strict=True))==src['BANDS'][j]
        exports=[json.loads(s) for s in (opts.folder/f'0-{j:02}.jsonl').read_text().splitlines()]
        records=re.findall(r'def z(\d+)_(\d+) : Record :=\n  ⟨cell (.*?),\n(.*?)⟩\n',line,re.S)
        assert len(exports)==len(records)==reports[j]['flow']>0
        dg=sha256()
        for i,((r,k,cell,polys),(side,input_box,values,n)) in enumerate(zip(records,exports,strict=True)):
            assert (int(r),int(k),side)==(j,i,0) and n>0
            bounds=list(map(int,re.findall(r'-?\d+',cell)))
            assert bounds==input_box and len(bounds)==8
            models=re.findall(r'\(model (\d+) #\[(.*?)\]\)',polys)
            assert len(models)==4
            for index,(radius,coeffs) in enumerate(models):
                coeffs=[int(x) for x in coeffs.split(',')]
                assert len(coeffs)==70
                assert [int(radius),coeffs]==values[[4,0,1,2][index]],(j,i,index)
            dg.update(repr((tuple(bounds),[tuple(v) for v in values],n)).encode('ascii'))
            counter+=1
        assert dg.hexdigest()==reports[j]['model_digest']
assert seen==set(range(41)) and counter==585
print('PASS all 41 contracting rows, 585 cells, 2,340 model radii and 163,800 coefficients.')

```

### File `verification/output_audit.py`

```python
"""An independent check of the exported section inequalities, using integers.

Requires the JSONL records written by models.py --all. Reads only the
geometry, coverage and job identifiers established by audit.py. No
floating-point numbers and no calls to the flow or return test functions.
This script checks the outputs, not the integration which produced them.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import lcm, prod
import json
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(__file__).resolve().parents[1]
F, D, Q = 10**12, 1 << 80, 10**15
# A monomial is a sorted word of length at most four, with repetitions.
words = [v for k in range(5) for v in combinations_with_replacement(range(4), k)]
assert len(words) == 70 and words[:5] == [(), (0,), (1,), (2,), (3,)]
# The real section is |z0| <= 1, |zi| <= 2/3 (i > 0) in group zero.
# Clear the common denominator 3^4 when evaluating the monomial norms.
R = 3**4
powers = [prod(2 if i else 3 for i in w) * 3**(4-len(w)) for w in words]

def full(model):
    err, coeff = model
    r = err + sum(abs(v) for v in coeff[1:])
    return coeff[0]-r, coeff[0]+r

def restricted(model, subtract=None):
    """Integer endpoints in units of 1 / (81 * 4 * F * D)."""
    err, coeff = model
    p = [4*F*c for c in coeff]
    if subtract is not None:
        a, b = subtract
        p[0] -= 2*(a+b)*D
        p[2] -= 3*(b-a)*D
    r = 4*F*R*err + sum(w*abs(c) for w,c in zip(powers[1:],p[1:],strict=True))
    return R*p[0]-r, R*p[0]+r

def norm_bound(outputs, cell, beta):
    widths = [cell[k+1]-cell[k] for k in (2,4,6)]
    # Multiply all the weights by 1000. Their ratios are unchanged.
    mu = 10 if beta < 885_000_000_000 else 40 if beta < 950_000_000_000 else 85
    weight = [0,1000,mu,2*mu//5]
    m = lcm(*widths)
    # speed / (4*F/(3*m)) in these rescaled weights
    s = [0]+[weight[k]*m//widths[k-1] for k in (1,2,3)]
    result = []
    for i, (err,coeff) in enumerate(outputs[:3],1):
        # A derivative term omits one factor of 2/3. Counting every
        # occurrence in a word includes the exact differentiation factor.
        poly = sum(w*abs(c)*sum(s[j] for j in word)
                   for w,c,word in zip(powers,coeff,words,strict=True))
        number = 2*F*(poly + 2*R*err*max(s))
        denom = R*m*D*weight[i]
        assert number*10**6 < 999999*denom
        result.append(Fraction(number,denom))
    return max(result)

def corner_value(box, clock, point):
    """Clear denominators in the normalized variables, then evaluate."""
    numerators, denominators = [], []
    for j in range(4):
        lo,hi = box[2*j:2*j+2]
        numerators.append((2*point[j]-lo-hi)*(2 if j else 1))
        denominators.append((hi-lo)*(3 if j else 1))
    m = lcm(*denominators)
    coords = [n*(m//d) for n,d in zip(numerators,denominators,strict=True)]
    assert max(map(abs,coords)) <= m
    term = sum(n*prod(coords[i] for i in w)*m**(4-len(w))
               for n,w in zip(clock[1],words,strict=True))
    return Fraction(term,m**4),clock[0]

def overlaps(patches):
    bound = Fraction(0)
    count = 0
    for (a,at),(b,bt) in combinations(patches,2):
        point = tuple(max(a[k],b[k]) for k in (0,2,4,6))
        if any(point[k//2] > min(a[k+1],b[k+1]) for k in (0,2,4,6)):
            continue
        assert point[0] < F
        ta, ra = corner_value(a,at,point)
        tb, rb = corner_value(b,bt,point)
        cost = (abs(ta-tb)+ra+rb)/D
        assert cost*100000 < 191
        bound = max(bound,cost)
        count += 1
    return count,bound

def up(x):
    return -((-x.numerator*Q)//x.denominator)

def walk(plan,visit):
    for side,(tree,root,ds,dt) in enumerate(plan):
        for flag,x in visit(iter(tree),root):
            if flag == "f":
                yield side,x,ds,dt

def audit_job(folder, item, geom, extrema, margin):
    g,j = item["group"],item["index"]
    tasks = walk(geom["plan"][g,j],geom["visit"])
    if g <= 1:
        beta,_,lo,hi,_,_ = geom["rows"][j]
    steps = count = 0
    patches = []
    digest = sha256()
    begin, end, correction = 40*D,0,0
    derivative = Fraction()
    progress = D
    def save(name,num,denom):
        assert num > 0, (g,j,count,name,num,denom)
        x = Fraction(num,denom)
        if name not in margin or x < margin[name][0]:
            margin[name] = (x,g,j,count)
    with (folder/f'{g}-{j:02}.jsonl').open() as f:
        for (side,x,ds,dt),line in zip(tasks,f,strict=True):
            tag,box,models,n = json.loads(line)
            assert side==tag and tuple(box)==x and type(n) is int and n>0
            assert len(box)==8 and all(type(v) is int for v in box)
            assert len(models)==5 and all(len(c)==70 and type(e) is int and e>=0 and
                all(type(q) is int for q in c) for e,c in models)
            digest.update(repr((x,[tuple(m) for m in models],n)).encode("ascii"))
            steps += n
            count += 1
            time = models[-1]
            t0,t1 = full(time)
            assert time[0] > 0 and (D if g==0 else 0) < t0 <= t1 < 40*D
            begin, end, correction = min(begin,t0),max(end,t1),max(correction,time[0])
            if g==0:
                (al,ah),s,t = [restricted(z) for z in models[:3]]
                dl,dh = restricted(models[0],box[2:4])
                unit = 4*F*R*D
                save("inner lower",max(al*F-lo*unit,dl*F),F*unit)
                save("inner upper",max(hi*unit-ah*F,-dh*F),F*unit)
                derivative = max(derivative,norm_bound(models,box,beta))
                patches.append((box,time))
            else:
                unit = D
                (al,ah),s,t,(rl,rh) = [full(z) for z in models[:4]]
                save("positive ratio",rl,D)
                save("overall amplitude",29*D-4*ah,4*D)
                if g==1:
                    if side:
                        save("above lower",al*F-lo*D,D*F)
                        step = D-rh
                    else:
                        save("below upper",hi*D-ah*F,D*F)
                        step = rl-D
                    assert step*20_000_000 > D
                    progress = min(progress,step)
                if g>=3:
                    if g==4:
                        assert al > 0
                    rows = geom["entry"]
                    indices = [k for k,(b,_,h,u,v) in enumerate(rows)
                               if b <= box[0] and ah*F < h*D and
                               max(map(abs,s))*F < u*D and max(map(abs,t))*F < v*D]
                    assert indices
                    index = min(indices)
                    b,_,h,ds,dt = rows[index]
                    save("entry upper",h*D-ah*F,D*F)
                key = (g,index,0) if g >= 3 else (g,j,side)
                # Tuple of outward bounds. Lower endpoints are stored
                # negated so that each coordinate is merged by a maximum.
                row = (-box[0],-al,ah,max(map(abs,s)),max(map(abs,t)),-rl,rh)
                old = extrema.get(key,(0,)+row)
                extrema[key] = (old[0]+1,)+tuple(max(i,k) for i,k in zip(old[1:],row,strict=True))
            save("s clearance",ds*unit-max(map(abs,s))*F,unit*F)
            save("t clearance",dt*unit-max(map(abs,t))*F,unit*F)
    assert count==item["flow"] and steps==item["steps"]
    assert digest.hexdigest()==item["model_digest"]
    assert begin*Q//D == item["min_time"]
    assert -(-end*Q//D) == item["max_time"]
    assert -(-correction*Q//D) == item["max_radius"]
    if g==0:
        n,cost = overlaps(patches)
        assert n==item["overlaps"] and up(cost)==item["corner"]
        assert up(derivative)==item["derivative"]
    elif g==1:
        assert progress*Q//D == item["progress"]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--table",type=Path,help="write aggregated bounds as JSON")
    args = parser.parse_args()
    geo = runpy.run_path(str(root/"verification/audit.py"))
    extrema,margin = {},{}
    for item in geo["jobs"]:
        audit_job(args.folder,item,geo,extrema,margin)
    assert sum(v[0] for v in extrema.values())==30406-585
    for key in sorted(margin):
        x,g,j,n = margin[key]
        print(f"{key} >= {x.numerator*Q//x.denominator} * 10^-15 in group {g}, job {j}, leaf {n}")
    table = []
    for (g,j,side),(count,nb,na,ah,s,t,nr,rh) in sorted(extrema.items()):
        table.append([g,j,side,count,-nb,-na,ah,s,t,-nr,rh])
    if args.table:
        args.table.write_text(json.dumps(table,separators=(',',':'))+'\n')
    print("Aggregated groups 1 through 4 into",len(table),"rows.")
    print("PASS 30,406 returns, 115 digests, every time and radius bound, "
          "all derivative, progress and corner bounds.")
if __name__=="__main__":
    main()
```

### File `verification/extrema.py`

```python
"""Reconstruct the table of 103 envelopes from the audited extrema."""
import json
from pathlib import Path
import runpy
import sys
if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(__file__).resolve().parents[1]
plan = runpy.run_path(str(root/'cert/check.py'))["PLAN"]
records = json.loads((root/'logs/extrema.json').read_text())
assert len(records)==103
data = {(g,j,s):nums for g,j,s,n,*nums in records}
assert len(data)==len(records)
assert sum(n for g,j,s,n,*nums in records)==29821
def write(g,j,s=0):
    a=data.pop((g,j,s))
    assert len(a)==7 and all(type(x) is int for x in a)
    return '⟨'+','.join(map(str,a))+'⟩'
def cases(xs):
    return ''.join(f'  if {c} then\n    {d}\n  else\n' for c,d in xs)+'    ⟨0,0,0,0,0,0,0⟩'
def progress(s):
    keys=[int(plan[1,j][s][1][0])//10000 for j in range(41)]
    assert len(set(keys))==len(keys)
    return cases([(f'r.left = {a}',write(1,j,s)) for j,a in enumerate(keys)])
def bridges():
    keys=[tuple(int(plan[2,j][0][1][i]) for i in [0,3]) for j in range(14)]
    assert len(set(keys))==14
    return cases([(f'j.left = {a} ∧ j.d.h = {b}',write(2,j)) for j,(a,b) in enumerate(keys)])
def entry(g,n):
    return '[\n    '+',\n    '.join(write(g,j) for j in range(n))+']'

numbers = f"""def belowLimit (r : Row) : Envelope :=
{progress(0)}

def aboveLimit (r : Row) : Envelope :=
{progress(1)}

def transferLimit (j : Job) : Envelope :=
{bridges()}

def minima : List Envelope := {entry(3,2)}

def upwardLimits : List Envelope := {entry(4,5)}
"""
assert not data
if '--show' in sys.argv:
    print(numbers,end='')
else:
    target=(root/'results/AASExtrema.lean').read_text()
    assert target.count(numbers)==1
    print("PASS 103 matching envelopes for all 29,821 noncontracting leaves.")
```

### File `verification/second/arithmetic.hpp`

```cpp
// Dyadic arithmetic for a second implementation. Only a proposed sequence
// of time polynomials is read from the first implementation. No split
// products, digit-by-digit division or arithmetic from cert/ are used.
// Compile with Clang 22 in C++20 mode and signed-overflow traps enabled.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace replay {
using I = __int128_t;
using Wide = _BitInt(256);
constexpr I U = I(1)<<80;
constexpr I CAP = I(1)<<108;
constexpr I IMAX = std::numeric_limits<I>::max();
static_assert(sizeof(I)==16 && sizeof(Wide)==32);

[[noreturn]] inline void error(const char* test, const char* file, int line) {
    throw std::runtime_error(std::string(file)+" line "+std::to_string(line)+" failed "+test);
}
#define REQUIRE(v) do { if(!(v)) replay::error(#v,__FILE__,__LINE__); } while(false)

inline I magnitude(I x) { return x < 0 ? -x : x; }
inline I small(Wide x) {
    REQUIRE(-Wide(IMAX) <= x && x <= Wide(IMAX));
    return I(x);
}
inline I floor_by(Wide n, I m) {
    REQUIRE(m>0);
    Wide q=n/m;
    if (n<0 && q*m!=n) --q;
    return small(q);
}
inline I ceil_by(Wide n, I m) { return -floor_by(-n,m); }
// Products of two signed 128-bit operands fit in a signed 256-bit word.
inline I floor_product(I a, I b) { return small((Wide(a)*b)>>80); }
inline I ceiling(Wide n) { return small(-((-n)>>80)); }
inline I upper(I a, I b) { return ceiling(Wide(a)*b); }
inline I lower_ratio(I a, I b) { return floor_by(Wide(a)*U,b); }
inline I upper_ratio(I a, I b) { return ceil_by(Wide(a)*U,b); }
inline I floor_small(I x, I n) {
    REQUIRE(n>0);
    I q=x/n;
    return q-I(x<0 && q*n!=x);
}
inline I ceil_small(I x, I n) { return -floor_small(-x,n); }

inline std::string digits(I x) {
    std::string s;
    I t=magnitude(x);
    do { s=char('0'+t%10)+s; t/=10; } while(t);
    if (x<0) s.insert(s.begin(),'-');
    return s;
}
inline I numeral(const std::string& s) {
    REQUIRE(!s.empty() && s.size()<=40);
    size_t i=(s[0]=='-');
    REQUIRE(i<s.size());
    I v=0;
    for (;i<s.size();++i) {
        REQUIRE(s[i]>='0' && s[i]<='9');
        v=10*v+(s[i]-'0');
    }
    return s[0]=='-' ? -v : v;
}

struct Ball {
    I mid=0, rad=0;
    Ball()=default;
    explicit Ball(I m,I r=0):mid(m),rad(r) { REQUIRE(r>=0); }
    I bound() const { return magnitude(mid)+rad; }
    I top() const { return mid+rad; }
    I bottom() const { return mid-rad; }
    friend Ball operator-(Ball a) { return Ball(-a.mid,a.rad); }
    friend Ball operator+(Ball a,Ball b) { return Ball(a.mid+b.mid,a.rad+b.rad); }
    friend Ball operator-(Ball a,Ball b) { return a+(-b); }
    friend Ball operator*(Ball a,Ball b) {
        REQUIRE(a.bound()<CAP && b.bound()<CAP);
        Wide c=Wide(a.mid)*b.mid;
        I m=small(c>>80);
        // Keep the entire radius numerator, including the fractional
        // part of the central product, before taking one ceiling.
        Wide err=(c-Wide(m)*U)+Wide(a.rad)*b.bound()+Wide(magnitude(a.mid))*b.rad;
        return Ball(m,ceiling(err));
    }
};
inline Ball scalar(I n,I d=1) {
    I m=lower_ratio(n,d);
    return Ball(m,Wide(m)*d!=Wide(n)*U);
}
inline Ball inv(const Ball& a) {
    const I t=magnitude(a.mid);
    REQUIRE(t>a.rad && t<CAP);
    const I q=lower_ratio(U,t);
    // One unit for rounding the proposed reciprocal if it was inexact.
    // The variation across a complex disc is at most r/(|c|(|c|-r)).
    I err=upper_ratio(upper_ratio(a.rad,t),t-a.rad);
    return Ball(a.mid<0 ? -q : q,err+(Wide(t)*q!=Wide(U)*U));
}
inline Ball operator/(const Ball& x,const Ball& y) { return x*inv(y); }

template<class T> using V = std::array<T,4>;
template<class T> using Mat = V<V<T>>;
using Vector = V<I>;
using Matrix = Mat<I>;
using Box = std::array<int64_t,8>;
constexpr int count=70;

} // namespace replay
```

### File `verification/second/arithmetic_test.cpp`

```cpp
// Report arithmetic results for the Python integer cross-check.
#include "comparison.hpp"
using namespace replay;
static I read_int() {
    std::string s;
    REQUIRE(bool(std::cin>>s));
    return numeral(s);
}
static Poly read_poly() {
    Poly p;
    p.error=read_int();
    for(auto& c:p.a) c=read_int();
    return p;
}
int main() {
    std::ios::sync_with_stdio(false);
    for(auto e:basis.power)
        std::cout << e[0] << ' ' << e[1] << ' ' << e[2] << ' ' << e[3] << '\n';
    for(auto v:constants.coefficients) std::cout << digits(v) << '\n';
    char k;
    while(std::cin>>k) {
        if(k=='S') {
            I x=read_int(),y=read_int();
            std::cout << digits(floor_product(x,y)) << ' ' << digits(upper(x,y))
                      << ' ' << digits(lower_ratio(x,y)) << ' ' << digits(upper_ratio(x,y))
                      << ' ' << digits(nearest(Wide(x)*y)) << '\n';
        } else {
            auto a=read_poly();
            REQUIRE(k=='I' || k=='P');
            auto b=(k=='P' ? a*read_poly() : inverse(a));
            std::cout << digits(b.error);
            for(I c:b.a) std::cout << ' ' << digits(c);
            std::cout << '\n';
        }
    }
    REQUIRE(std::cin.eof());
}
```

### File `verification/second/arithmetic_test.py`

```python
"""Exact integer checks for the second arithmetic implementation.
All 4,900 terms of a product are combined over the full degree-eight
basis. The code does not pack any coefficients or truncate a convolution.
"""
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import random
import subprocess
import sys
if not __debug__:
    raise RuntimeError("Enable assertions.")
U = 1<<80
rng = random.Random(20261222)
powers = sorted((p for p in product(range(5),repeat=4) if sum(p)<=4),
                key=lambda p:(sum(p),tuple(-x for x in p)))
assert len(powers)==70
def key(p):
    return sum(k*9**i for i,k in enumerate(p))
ids = [key(p) for p in powers]
def direct(x,y):
    # A radix-9 code is injective through degree eight, with no carries.
    z={}
    for i,a in zip(ids,x,strict=True):
        for j,b in zip(ids,y,strict=True):
            z[i+j]=z.get(i+j,0)+a*b
    return z

def ceiling(n,d):
    return -((-n)//d)

def scalar_cases():
    vals = [0,1,-1,U,-U,U-1,U+1,2**40-1,2**64+1,2**99-1,1-2**99]
    for n in vals:
        for d in [1<<66,U,3*U-1,7*U+1,(1<<101)-1]:
            yield n,d
    for _ in range(32000):
        yield rng.randrange(1-(1<<101),1<<101),rng.randrange(1<<58,1<<101)

def polynomials():
    def model():
        n=rng.randrange(1,93)
        return rng.randrange(1<<48),[rng.randrange(-(1<<n),1<<n) for _ in range(70)]
    for _ in range(256):
        yield model(),model()
    for _ in range(128):
        r,c=model()
        c[0]=rng.choice((-1,1))*(sum(map(abs,c[1:]))+r+rng.randrange(U//8,3*U))
        yield (r,c),None

def main():
    s=list(scalar_cases())
    items=list(polynomials())
    buf=[f"S {n} {d}" for n,d in s]
    for (r,x),b in items:
        z=['I' if b is None else 'P',r,*x]
        if b is not None:z.extend([b[0],*b[1]])
        buf.append(' '.join(map(str,z)))
    r=subprocess.run([str(Path(sys.argv[1]).resolve())],input='\n'.join(buf)+'\n',
                     text=True,check=True,stdout=subprocess.PIPE)
    lines=iter(r.stdout.splitlines())
    for p in powers:
        assert tuple(map(int,next(lines).split()))==p
    for j in range(16):
        w=sum(Fraction((-1)**i,factorial(i)*factorial(j)*(i+j+1)) for i in range(19))
        assert int(next(lines))==ceiling(w.numerator*U,w.denominator)
    for x,y in s:
        a,b,c,d,e=map(int,next(lines).split())
        assert (a,b,c,d,e)==(x*y//U,ceiling(x*y,U),x*U//y,ceiling(x*U,y),(x*y+U//2)//U)
    for (r,x),second in items:
        rad,*p=map(int,next(lines).split())
        assert len(p)==70 and rad>=0
        if second is None:
            err=direct(x,p)
            err[0]-=U*U
            gap=abs(x[0])-r-sum(map(abs,x[1:]))
            assert gap>0
            assert rad*gap>=sum(map(abs,err.values()))+r*sum(map(abs,p))
        else:
            q,y=second
            err=direct(x,y)
            for i,z in zip(ids,p,strict=True):err[i]-=U*z
            assert rad*U>=sum(map(abs,err.values()))+r*sum(map(abs,y))+q*sum(map(abs,x))+r*q
    assert next(lines,None) is None
    print("PASS 70 monomials, 16 integral bounds,",len(s),"scalar cases, "
          "256 full products, 128 full inverse residuals.")

if __name__=="__main__":
    main()
```

### File `verification/second/charts.hpp`

```cpp
// Charts and return functions of AASCharts. The constants are exact
// decimal rationals. A Ball encloses a complex number, never a sample.
#pragma once
#include "polynomial.hpp"

namespace replay {
inline const Ball ONE(U), DI=scalar(322581,100000), DE=scalar(112903,100000),
    DV=scalar(741935,100000), K=DE/scalar(135796,10),
    G=(scalar(301451,10000)*DI)/DV, M=K*G;
constexpr I F=1000000000000LL;
inline Poly affine(const Box& box,int j,bool big) {
    I l=box[2*j], h=box[2*j+1];
    REQUIRE(-8*F<l && l<h && h<8*F);
    Poly p(scalar(l+h,2*F));
    const auto a=big ? scalar(3*(h-l),4*F) : scalar(h-l,2*F);
    p.a[j+1]=a.mid;
    p.error+=a.rad;
    return p;
}

inline Poly profile(const Poly& b,const Poly& a,int j) {
    // Horner polynomials in the two coordinates (100*b-88)/12 and
    // 2*a/(a+2). The entries agree with offS and offT in the proof.
    constexpr int row[2][4][3]={
        {{52501590,-6169842,130873},{9369718,5341731,707284},
         {585474,-1674239,-1518183},{1424701,-770773,1298672}},
        {{3001448,292770,-45058},{-338050,-290407,976},
         {-125335,79261,128666},{-75482,56548,-122642}}
    };
    REQUIRE(j==0 || j==1);
    Poly u=(scalar(100)*b-Poly(scalar(88)))/12;
    Poly v=(scalar(2)*a)/(a+Poly(scalar(2)));
    Poly h;
    for(int k=3;k>=0;k--) {
        auto z=[&](int i) { return scalar(row[j][k][i],100000000); };
        h=Poly(z(0))+(Poly(z(1))+z(2)*u)*u+h*v;
    }
    return h;
}

template<class T> inline T ell(const V<T>& x) { return x[0]+x[2]+K*x[1]+M*x[3]; }
inline I ell_bound(const Vector& v) {
    return v[0]+v[2]+ceiling(Wide(K.bound())*v[1]+Wide(M.bound())*v[3]);
}

struct Chart {
    const int group;
    const bool centered;
    Poly b,a,p,q,v,h;
    Poly scale{ONE},source{};
    State base{},start{};
    DiscState equilibrium{};
    Ball factor{};

    Chart(int g,const Box& box,bool relative):group(g),centered(relative) {
        REQUIRE(0<=g && g<=4);
        REQUIRE(g!=3 || centered);
        REQUIRE(g!=4 || !centered);
        b=affine(box,0,false);
        a=affine(box,1,g==0);
        const Poly s=affine(box,2,g==0),t=affine(box,3,g==0);
        const Poly one(ONE);
        const Poly denom=Poly(G*M)+(G*(ONE+K))*b+b*b;
        v=(Poly(G)-DI*b)/denom;
        q=b*v;
        p=inv(G)*(b*(Poly(DI)+q));
        h=(one-b)*v;
        if(g==4) {
            // Upward crossing of Y=1/8.
            Poly y(scalar(1,8));
            start={a,y,s,(y+h)*t};
        } else if (g==3) {
            // Section at a minimum, with A=(q-9/100)*r.
            scale=(q-Poly(scalar(9,100)))*a;
            Poly L=v-scale;
            Poly z=s-one;
            Poly u=((one-h/L)*z-((one-b)*(Poly(DI)+q))/L-G*(p*t))/(G*(one+scale*t));
            start={u,-one,z,L*t-one};
        } else {
            // Positive peak. The untrusted flag is free to select either
            // chart. Each must validate all its own denominators.
            const Poly y=q+a;
            const Poly z=one-(s+profile(b,a,0));
            const Poly w=one-(t+profile(b,a,1))*(v+a);
            const Poly W=v+a*w;
            if(centered) {
                scale=a;
                start={(Poly(DI)+q+y*z-G*(p*w))/(G*W),one,z,w};
            } else {
                Poly Z=q+a*z;
                start={((Poly(DI)+Z)*y)/(G*W),y,Z,W};
            }
        }
        if(centered) base={p,q,q,v};
        else source=h;
        equilibrium=enclosure(base);
        factor=scale.image();
    }

    State read(const State& x) const {
        Poly amp,ratio,S,T;
        if (centered) {
            ratio=x[1];
            amp=scale*ratio;
            const Poly r=inverse(ratio);
            S=(x[1]-x[2])*r;
            T=((x[1]-x[3])*r)/(v+amp);
        } else {
            amp=x[1]-q;
            const Poly r=inverse(amp);
            S=(x[1]-x[2])*r;
            T=((x[1]+h-x[3])*r)/(x[1]+h);
            ratio=(group==4 ? amp : amp/a);
        }
        return {amp,S-profile(b,amp,0),T-profile(b,amp,1),ratio};
    }

    State rhs(const State& x) const {
        Poly physicalU=base[0]+scale*x[0],Z=base[2]+scale*x[2],W=base[3]+scale*x[3];
        return {(centered ? Poly{} : x[0])-physicalU*ell(x),
                G*(W*x[0]+base[0]*x[3])-(Poly(DI)+Z)*x[1]-base[1]*x[2],
                DE*(x[1]-x[2]),DV*(x[1]-x[3]+source)};
    }
    Ball slope(const State& x,const State& f) const {
        State y;
        for(int i=0;i<4;i++) y[i]=base[i]+scale*x[i];
        Poly result=G*(y[3]*f[0]+y[0]*f[3])-(Poly(DI)+y[2])*f[1]-y[1]*f[2];
        return result.image();
    }
    Mat<Ball> jac(const DiscState& x,bool constant) const {
        DiscState y;
        for(int i=0;i<4;i++) y[i]=(constant?equilibrium[i]:Ball{})+factor*x[i];
        // At order zero this is Chart.jac_physical, using ell(base)=1
        // in the relative chart. Other orders use only the linear terms.
        Mat<Ball> r{};
        r[0]={-ell(y)-y[0], -K*y[0], -y[0], -M*y[0]};
        r[1]={G*y[3], -y[2], -y[1], G*y[0]};
        if(constant) {
            r[0][0]=r[0][0]+ONE;
            r[1][1]=r[1][1]-DI;
            r[2][1]=DE;
            r[2][2]=-DE;
            r[3][1]=DV;
            r[3][3]=-DV;
        }
        return r;
    }
};
} // namespace replay
```

### File `verification/second/compare_inputs.cpp`

```cpp
// Differential test of the two input implementations. This is separate
// from the independent verifier, which never imports the earlier code.
#include "charts.hpp"
#include "../../cert/field.hpp"
using namespace replay;
int main() {
    Box box;
    int group,n=0,matched=0,tighter=0;
    while (std::cin>>group) {
        for(auto& k:box) REQUIRE(bool(std::cin>>k));
        aas::Input a(group,box);
        Chart b(group,box,a.field.scaled);
        auto test=[&](const aas::Model& x,const Poly& y) {
            REQUIRE(x.a==y.a);
            REQUIRE(y.error<=x.r);
            matched++;
            tighter+=y.error<x.r;
        };
        for(int i=0;i<4;i++) {
            test(a.start[i],b.start[i]);
            test(a.field.base[i],b.base[i]);
        }
        test(a.field.alpha,b.scale);
        test(a.field.shift,b.source);
        ++n;
    }
    REQUIRE(std::cin.eof() && n>0);
    std::cout << "PASS " << n << " input cells, " << matched << " model centers, "
              << tighter << " strictly smaller radii.\n";
}
```

### File `verification/second/comparison.hpp`

```cpp
// The independent matrix proof. Scalar products stay on the 2^-160
// grid until the last sum. Fundamental coefficients and transported
// columns round to nearest, with an error budget of 2^-81 per product.
#pragma once
#include "residual.hpp"
namespace replay {
constexpr int L=12;
constexpr int64_t fact(int n) { return n ? n*fact(n-1) : 1; }
constexpr int64_t binom(int a,int b) { return fact(a)/(fact(a-b)*fact(b)); }
inline I nearest(Wide numerator) { return small((numerator+U/2)>>80); }
inline void check_size(const Vector& v) {
    for(I x:v) REQUIRE(magnitude(x)<CAP);
}
inline void check_size(const Matrix& A) { for(const auto& row:A) check_size(row); }
inline Vector action(const Matrix& a,const Vector& v) {
    check_size(a);
    check_size(v);
    Vector w{};
    for(int i=0;i<4;i++) {
        Wide z=0;
        for(int j=0;j<4;j++) z+=Wide(a[i][j])*v[j];
        w[i]=ceiling(z);
    }
    return w;
}

struct Constants {
    std::array<I,16> coefficients{};
    std::array<std::array<int,L+1>,L+1> binomials{};
    Constants() {
        // Use exact rational summands in Horner. The alternating sum
        // has one common denominator dividing 18! * j! * lcm(1,...,34).
        int64_t common=1;
        for(int i=1;i<=34;i++) common=std::lcm(common,int64_t(i));
        REQUIRE(common<(1LL<<52));
        for(int j=0;j<=15;j++) {
            Wide denom=Wide(fact(18))*common*fact(j);
            Wide n=0;
            for(int i=0;i<=18;i++) {
                Wide v=Wide(fact(18)/fact(i))*(common/(1+i+j));
                REQUIRE(v*fact(i)*fact(j)*(1+i+j)==denom);
                n+=i%2 ? -v : v;
            }
            REQUIRE(n>0);
            coefficients[j]=small((n*U+(denom-1))/denom);
            REQUIRE(coefficients[j]>0);
        }
        for(int i=0;i<=L;i++) for(int j=0;j<=i;j++)
            binomials[i][j]=int(binom(i,j));
    }
};
inline const Constants constants{};

inline Matrix integral(const Matrix& C) {
    for(auto& row:C) {
        I sum=0;
        for(I x:row) { REQUIRE(x>=0); sum+=x; }
        REQUIRE(sum<=15*U);
    }
    Matrix bound;
    for(auto& row:bound) row.fill(ceil_small(6*U,fact(17)));
    for(int n=15;n>=0;n--) {
        check_size(bound);
        Matrix new_bound{};
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
            Wide sum=0;
            for(int k=0;k<4;k++) sum+=Wide(C[i][k])*bound[k][j];
            new_bound[i][j]=ceiling(sum)+(i==j ? constants.coefficients[n] : 0);
        }
        bound=new_bound;
    }
    return bound;
}

struct LinearBounds {
    Matrix endpoint{},envelope{},remainder{},variation{},H{};
    LinearBounds(const Chart& c,const TubeCoefficients& path,Ball time) {
        std::array<Matrix,N+1> A{};
        Matrix C{};
        for(int n=0;n<=N;n++) {
            Mat<Ball> jac=c.jac(path[n],n==0);
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
                auto y=jac[i][j]*time;
                A[n][i][j]=y.mid;
                variation[i][j]+=y.rad;
                if(i==j) C[i][j]+=y.rad+(n>0 ? std::max(I(0),y.mid) : y.mid);
                else C[i][j]+=y.bound();
            }
            check_size(A[n]);
        }
        for(int i=0;i<4;i++) C[i][i]=std::max(I(0),U+C[i][i]);
        H=integral(C);

        // Taylor coefficients of the fundamental matrix. Take the
        // products in Rounded to be exact. Only round after summing and
        // dividing by n. The charge 5 n e from AASFlow is then sufficient.
        std::array<Matrix,L+1> D{};
        for(int i=0;i<4;i++) D[0][i][i]=U;
        for(int n=1;n<=L;n++) {
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
                Wide z=0;
                for(int s=0;s<n;s++) for(int k=0;k<4;k++)
                    z+=Wide(A[s][i][k])*D[n-1-s][k][j];
                // floor((z/U + n/2)/n) can use a shift before division.
                D[n][i][j]=floor_small(small((z+n*(U/2))>>80),n);
                REQUIRE(magnitude(D[n][i][j])<CAP);
            }
        }
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
            // Sum the absolute factors first, multiplying on the fine
            // grid. The lower limit is max(0,12-s) for the time tail.
            Wide tail=0;
            for(int k=0;k<4;k++) {
                I total=0;
                for(int s=0;s<=N;s++) {
                    if(s<=L) total+=magnitude(D[L-s][k][j]);
                    tail+=Wide(magnitude(A[s][i][k]))*total;
                }
            }
            remainder[i][j]=ceiling(tail)+5*L*(L+1)/4;
            for(int r=0;r<=L;r++) {
                endpoint[i][j]+=D[r][i][j];
                I bernstein=D[0][i][j];
                for(int k=1;k<=r;k++) {
                    const I m=constants.binomials[L][k];
                    const I z=D[k][i][j]*constants.binomials[r][k];
                    bernstein+=floor_small(z+m/2,m);
                }
                envelope[i][j]=std::max(envelope[i][j],magnitude(bernstein)+(r+1)/2);
            }
        }
        check_size(endpoint);
    }
};

struct ErrorHull {
    std::vector<Vector> gen;
    Vector width{};
    void enlarge(const Vector& cost) {
        check_size(cost);
        for(int i=0;i<4;i++) {
            REQUIRE(cost[i]>=0);
            if(cost[i]>0) {
                Vector v{};
                v[i]=cost[i];
                gen.push_back(v);
                width[i]+=cost[i];
            }
        }
    }
    explicit ErrorHull(State& x) {
        Vector err;
        for(int i=0;i<4;i++) {
            err[i]=x[i].error;
            x[i].error=0;
        }
        enlarge(err);
    }
    void carry(const LinearBounds& a,const Vector& defect,I bil) {
        Vector head=action(a.envelope,width);
        Vector cost=plus(plus(defect,action(a.variation,head)),action(a.remainder,width));
        Vector linear=action(a.H,cost);
        // Iterate monotonically starting from zero extra allowance.
        // On termination the *strict* inequality is checked explicitly.
        Vector outer=linear;
        Vector radius{};
        bool ok=false;
        for(int n=0;n<128 && !ok;n++) {
            for(I& x:outer) ++x;
            Vector trial=plus(head,outer);
            check_size(trial);
            auto v=action(a.H,quadratic(trial));
            ok=true;
            for(int i=0;i<4;i++) {
                radius[i]=linear[i]+upper(bil,v[i]);
                if(radius[i]>=outer[i]) ok=false;
            }
            if(!ok) outer=radius;
        }
        REQUIRE(ok);
        for(int i=0;i<4;i++) REQUIRE(radius[i]<outer[i]);
        // Four independent nearest roundings per component and generator.
        width={};
        for(auto& vector:gen) {
            check_size(vector);
            Vector next{};
            for(int i=0;i<4;i++) {
                for(int j=0;j<4;j++) next[i]+=nearest(Wide(a.endpoint[i][j])*vector[j]);
                width[i]+=magnitude(next[i]);
                radius[i]+=2;
            }
            vector=next;
        }
        enlarge(radius);
    }
};
} // namespace replay
```

### File `verification/second/paths.cpp`

```cpp
// Untrusted choices of polynomial time increments using the #17917
// predictor. The second checker never links this file or any cert/ code.
#include "../../cert/flow.hpp"
using namespace aas;

static void output(const Model& h) {
    insist(h.r == 0);
    int end = count;
    while (end && h.a[end-1] == 0) --end;
    std::cout << end;
    for (int pos=0; pos<end; ++pos) std::cout << ' ' << decimal(h.a[pos]);
    std::cout << '\n';
}
int main() {
    std::ios::sync_with_stdio(false);
    int group;
    Box box;
    while (std::cin >> group) {
        for (auto& n : box) if (!(std::cin >> n)) return 2;
        Input data(group,box);
        Flight traj(data);
        Int goal=predict(data);
        insist(goal>0 && goal<30*one);
        int pieces=int(larger(12*goal,one));
        Int gain=0;
        if(group<3 && data.beta.c()>=955*one/1000 && data.z.c()>=one &&
           (data.beta.c()>=985*one/1000 || data.z.c()>=2*one))
            gain=min(one,(32*one+14*data.z.c())/100);
        std::cout << pieces+1 << ' ' << int(data.field.scaled) << '\n';
        for(int i=0;i<pieces;++i) {
            Model h=refocus(data.field,traj.x,goal/pieces,gain);
            output(h);
            traj.advance(h);
        }
        output(shift_time(data.field,traj.x));
        std::cout << std::flush;
    }
    return std::cin.eof() ? 0 : 3;
}
```

### File `verification/second/paths.py`

```python
"""Produce time-polynomial schedules for the independent second verifier.

Input is the JSONL directory from verification/models.py --all.
Only proposed polynomials and the choice of chart are saved. The
calculation which proposed them need not be correct.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions.")

def make(arg):
    source,folder,binary = arg
    group,j = map(int,source.stem.split('-'))
    target = folder/(source.stem+'.paths')
    proc = subprocess.Popen([str(binary)],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    cells = steps = 0
    digest = sha256()
    try:
        with source.open() as inp, tempfile.NamedTemporaryFile('wb',dir=folder,delete=False) as out:
            def emit(line):
                digest.update(line)
                out.write(line)
            for record in inp:
                _,box,models,n = json.loads(record)
                args = (' '.join(map(str,[group,*box]))+'\n').encode('ascii')
                proc.stdin.write(args)
                proc.stdin.flush()
                line = proc.stdout.readline()
                number,scaled = map(int,line.split())
                assert 0 < number == n and scaled in (0,1)
                emit(args)
                emit(line)
                stamp = [0]*70
                for _ in range(n):
                    line = proc.stdout.readline()
                    k,*terms = map(int,line.split())
                    assert 0<=k==len(terms)<=70
                    for i,x in enumerate(terms):
                        stamp[i]+=x
                    emit(line)
                assert stamp==models[4][1]
                cells+=1
                steps+=number
        proc.stdin.close()
        assert proc.stdout.read()==b'' and proc.wait()==0
        Path(out.name).replace(target)
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
    return group,j,cells,steps,digest.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('target',type=Path)
    parser.add_argument('predictor',type=Path)
    parser.add_argument('--jobs',type=int,default=2)
    a = parser.parse_args()
    a.target.mkdir(parents=True,exist_ok=True)
    jobs = [(s,a.target,a.predictor.resolve()) for s in sorted(a.source.glob('?-??.jsonl'))]
    assert len(jobs)==115
    cells = steps = 0
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for i,j,c,n,h in pool.map(make,jobs):
            print(i,j,c,n,h,flush=True)
            cells += c
            steps += n
    assert (cells,steps)==(30406,1911518)
    print("PASS 30,406 schedules and 1,911,518 increments reproduce all clock polynomials.")
if __name__=="__main__":
    main()
```

### File `verification/second/polynomial.hpp`

```cpp
// Independent degree-four polynomial arithmetic. The same choice of
// nominal coefficients permits direct comparison with AASRecords*.lean.
// All upward bounds are recomputed. The radii need not match.
#pragma once
#include "arithmetic.hpp"

namespace replay {

struct Basis {
    using Exponent = V<unsigned>;
    struct Pair { unsigned char i,j; };
    std::array<Exponent,count> power{};
    std::array<unsigned,count> degree{};
    std::array<std::vector<Pair>,count> factors;
    int pos=0;
    void append(Exponent e, int left, int first) {
        if (!left) {
            REQUIRE(pos<count);
            power[pos]=e;
            degree[pos++]=std::accumulate(e.begin(),e.end(),0u);
            return;
        }
        for (int i=first;i<4;i++) {
            ++e[i];
            append(e,left-1,i);
            --e[i];
        }
    }
    Basis() {
        for(int d=0;d<=4;d++) append({},d,0);
        REQUIRE(pos==count);
        int n=0;
        // For each target exponent enumerate all its divisors. Each
        // ordered decomposition occurs once, including diagonal terms.
        for(int k=0;k<count;k++) {
            auto a=power[k];
            int multiplicity=1;
            for(unsigned x:a) multiplicity*=1+x;
            for (int i=0;i<count;i++) {
                auto p=power[i];
                auto q=a;
                bool ok=true;
                for(int l=0;l<4;l++) {
                    if (p[l]>q[l]) { ok=false; break; }
                    q[l]-=p[l];
                }
                if (!ok) continue;
                auto it=std::find(power.begin(),power.end(),q);
                REQUIRE(it!=power.end());
                factors[k].push_back({uint8_t(i),uint8_t(it-power.begin())});
                ++n;
            }
            REQUIRE(int(factors[k].size())==multiplicity);
        }
        REQUIRE(n==495);
    }
};
inline const Basis basis{};

struct Poly {
    std::array<I,count> a{};
    I error=0;
    Poly()=default;
    explicit Poly(Ball b):error(b.rad) { a[0]=b.mid; }
    Ball image() const {
        I t=error;
        for(int j=1;j<count;j++) t+=magnitude(a[j]);
        return Ball(a[0],t);
    }
    Poly nominal() const { Poly p=*this; p.error=0; return p; }
    Poly& operator+=(const Poly& b) {
        for(int i=0;i<count;i++) a[i]+=b.a[i];
        error+=b.error;
        return *this;
    }
    friend Poly operator-(Poly x) {
        for(I& c:x.a) c=-c;
        return x;
    }
    friend Poly operator+(Poly x,const Poly& y) { x+=y; return x; }
    friend Poly operator-(Poly x,const Poly& y) {
        for(int i=0;i<count;i++) x.a[i]-=y.a[i];
        x.error+=y.error;
        return x;
    }
    friend Poly operator*(Ball x,Poly y) {
        const I bound=y.image().bound();
        REQUIRE(bound<CAP && x.bound()<CAP);
        Wide s=Wide(x.rad)*bound+Wide(magnitude(x.mid))*y.error;
        for(I& c:y.a) {
            Wide exact=Wide(c)*x.mid;
            c=small(exact>>80);
            s+=exact-Wide(c)*U;
        }
        y.error=ceiling(s);
        return y;
    }
    friend Poly operator/(Poly p,int n) {
        REQUIRE(n>0 && n<=1000000);
        I r=p.error;
        for(I& c:p.a) {
            I q=floor_small(c,n);
            r+=c-I(n)*q;
            c=q;
        }
        p.error=ceil_small(r,n);
        return p;
    }
};

// Integer coefficients scaled down together using truncation towards zero.
// We compute the omitted norm from the reconstructed coefficients.
struct Reduced {
    std::array<int64_t,count> term{};
    std::array<I,5> norm{};
    I total=0, kept=0, error=0;
    int shift=0;
    Reduced()=default;
    explicit Reduced(const Poly& p):error(p.error) {
        REQUIRE(error>=0 && error<CAP);
        for(I v:p.a) total+=magnitude(v);
        REQUIRE(total<(I(1)<<101));
        while(total>=(I(1)<<(62+shift))) ++shift;
        for(int i=0;i<count;i++) {
            I x=p.a[i];
            I v=magnitude(x)>>shift;
            REQUIRE(v<(I(1)<<62));
            term[i]=int64_t(x<0 ? -v : v);
            norm[basis.degree[i]]+=v<<shift;
        }
        for(I v:norm) kept+=v;
        REQUIRE(kept<=total && (kept>>shift)<(I(1)<<62));
    }
};

inline void add_product(Poly& p,const Reduced& a,const Reduced& b) {
    // Triangle bound, first for both input discs, then for both losses.
    Wide loss=Wide(a.error)*(b.total+b.error)+Wide(a.total)*b.error;
    loss+=Wide(a.total-a.kept)*b.total+Wide(a.kept)*(b.total-b.kept);
    // Only the retained input polynomials remain. Discard degree > 4.
    for(int i=1;i<=4;i++) for(int j=5-i;j<=4;j++)
        loss+=Wide(a.norm[i])*b.norm[j];
    const int d=a.shift+b.shift, bits=80-d;
    REQUIRE(0<bits && bits<=80);
    I round=0;
    const I mask=(I(1)<<bits)-1;
    for(int k=0;k<count;k++) {
        I sum=0;
        // Absolute sum < 2^124 before the final shift, by the two
        // <2^62 bounds. All intermediate sums satisfy the same bound.
        for(auto pair:basis.factors[k])
            sum+=I(a.term[pair.i])*b.term[pair.j];
        p.a[k]+=sum>>bits;
        round+=sum&mask;
    }
    // Express all discarded fractions in units of 2^-160 before rounding.
    p.error+=ceiling(loss+(Wide(round)<<d));
}
inline Poly operator*(const Poly& a,const Poly& b) {
    Poly p;
    add_product(p,Reduced(a),Reduced(b));
    return p;
}
inline Poly inverse(const Poly& x) {
    auto range=x.image();
    const I gap=magnitude(range.mid)-range.rad;
    REQUIRE(gap>0);
    // Any polynomial proposal is admissible. Its error is determined
    // afterwards from a fresh enclosure of 1-x*p.
    const Ball z(inv(Ball(range.mid)).mid);
    Poly p(z),h=x.nominal(),one(Ball{U});
    h.a[0]=0;
    for(int j=0;j<4;j++) p=(z*(one-h*p)).nominal();
    const I residual=(one-x*p).image().bound();
    p.error=upper_ratio(residual,gap);
    return p;
}
inline Poly operator/(const Poly& a,const Poly& b) { return a*inverse(b); }
using State=V<Poly>;
using DiscState=V<Ball>;
inline DiscState enclosure(const State& x) {
    DiscState y;
    for(int i=0;i<4;i++) y[i]=x[i].image();
    return y;
}
} // namespace replay
```

### File `verification/second/replay.sh`

```bash
#!/usr/bin/env bash
# Independent replay of the interval integrations, given the models to compare.
# Assumes a Linux Clang 22 toolchain with GCC's libstdc++ headers. CXX can
# be set to the clang executable bundled with Lean (see the README).
set -euo pipefail
cd "$(dirname "$0")/../.."
models=${1:?Usage: bash verification/second/replay.sh MODELS [SCHEDULES]}
schedules=${2:-$(mktemp -d)}
test -d "$models"
mkdir -p "$schedules"
work=$(mktemp -d)
echo "Temporary binaries in $work"
echo "Schedules in $schedules"
CC=${CXX:-clang++}
JOBS=${JOBS:-2}
args=(--driver-mode=g++ --gcc-install-dir="$(dirname "$(g++ -print-libgcc-file-name)")"
        -stdlib=libstdc++ -isystem "$(g++ -print-file-name=include)" -std=c++20 -O3
        -fsanitize=undefined -fsanitize-trap=all -ftrapv -D_GLIBCXX_ASSERTIONS
        -Wall -Wextra -Wshadow -Wconversion -Wno-sign-conversion)
"$CC" --version | head -n 1
make_bin() {
    "$CC" "${args[@]}" "verification/second/$1.cpp" -lgcc_s -o "$work/$1"
}
make_bin arithmetic_test
make_bin compare_inputs
make_bin verify
python3 -I verification/second/arithmetic_test.py "$work/arithmetic_test"
python3 -I - "$models" <<'PY' | "$work/compare_inputs"
from pathlib import Path
import json,sys
count=0
for path in sorted(Path(sys.argv[1]).glob('?-??.jsonl')):
    with path.open() as src:
        for record in src:
            print(int(path.stem[0]),*json.loads(record)[1])
            count+=1
assert count==30406
PY
if [[ "${USE_PATHS:-0}" == 0 ]]; then
    make_bin paths
    python3 -I verification/second/paths.py "$models" "$schedules" "$work/paths" --jobs "$JOBS"
fi
python3 -I verification/second/verify.py "$models" "$schedules" "$work/verify" --jobs "$JOBS"
```

### File `verification/second/residual.hpp`

```cpp
// Time polynomial and its defect in the scaled independent variable
// s in [0,1]. h can be a complex polynomial in four parameters.
#pragma once
#include "charts.hpp"
namespace replay {
constexpr int N=15;
using TubeCoefficients=std::array<DiscState,N+1>;
inline Vector size(const DiscState& b) {
    return {b[0].bound(),b[1].bound(),b[2].bound(),b[3].bound()};
}
inline Vector plus(Vector a,const Vector& b) {
    for(int i=0;i<4;i++) a[i]+=b[i];
    return a;
}
inline Vector quadratic(const Vector& z) {
    I p=upper(z[0],z[3]);
    return {upper(z[0],ell_bound(z)),upper(G.bound(),p)+upper(z[1],z[2]),0,0};
}

struct Expansion {
    TubeCoefficients tube;
    Vector defect{};
    State finish;
    Expansion(const Chart& c,const State& start,const Poly& h):finish(start) {
        REQUIRE(h.error==0);
        // Evaluate each of the 15 diagonal coefficients of h F(X).
        // Each nonzero nominal coefficient X_{l+1} discards a radius.
        // Multiplication by l+1 charges that radius in the defect.
        Reduced time(h);
        std::array<Reduced,N> py,pu,physU,physW,physZ,linear;
        State x=start;
        for(int i=0;i<4;i++) REQUIRE(x[i].error==0);
        tube[0]=enclosure(x);
        for(int n=0;n<N;n++) {
            auto physical=[&](int i) {
                Poly y=c.centered ? c.scale*x[i] : x[i];
                if(n==0) y+=c.base[i];
                return Reduced(y);
            };
            pu[n]=Reduced(x[0]);
            py[n]=Reduced(x[1]);
            physU[n]=physical(0);
            physZ[n]=physical(2);
            physW[n]=physical(3);
            linear[n]=Reduced(ell(x));
            Poly infection,clearance,load;
            for(int j=0;j<=n;j++) {
                add_product(infection,pu[j],physW[n-j]);
                add_product(clearance,py[j],physZ[n-j]);
                add_product(load,linear[j],physU[n-j]);
            }
            if(c.centered) {
                infection+=c.p*x[3];
                clearance+=c.q*x[2];
            }
            State rate={
                (c.centered ? -load : x[0]-load),
                G*infection-DI*x[1]-clearance,
                DE*(x[1]-x[2]),
                DV*(x[1]-x[3]+(n==0 ? c.source : Poly{}))};
            for(int i=0;i<4;i++) {
                Poly step;
                add_product(step,Reduced(rate[i]),time);
                step=step/(n+1);
                defect[i]+=(n+1)*step.error;
                x[i]=step.nominal();
                finish[i]+=x[i];
            }
            tube[n+1]=enclosure(x);
        }
        check_tail(c,h.image().bound());
    }
    void check_tail(const Chart& chart,I time_norm) {
        // Bound the degree-15 affine term, then sum all quadratic pairs
        // of degree at least 15 after clearing one common denominator.
        const Vector z=size(tube[N]),b=size(chart.equilibrium);
        Vector cost{};
        cost[0]=chart.centered ? upper(b[0],ell_bound(z)) : z[0];
        cost[1]=upper(G.bound(),ceiling(Wide(b[0])*z[3]+Wide(b[3])*z[0]))
               +ceiling(Wide(DI.bound()+b[2])*z[1]+Wide(b[1])*z[2]);
        cost[2]=upper(DE.bound(),z[1]+z[2]);
        cost[3]=upper(DV.bound(),z[1]+z[3]);
        std::array<Vector,N+1> cap;
        for(int j=0;j<=N;j++) {
            cap[j]=size(tube[j]);
            for(I t:cap[j]) REQUIRE(t<CAP);
        }
        // ell_bound uses the full column sum for each tail separately.
        // This order avoids paying a rounding unit for every pair.
        Wide ll=0,uw=0,yz=0;
        for(int i=0;i<=N;i++) {
            Vector t{};
            for(int j=N-i;j<=N;j++) t=plus(t,cap[j]);
            ll+=Wide(cap[i][0])*ell_bound(t);
            uw+=Wide(cap[i][0])*t[3];
            yz+=Wide(cap[i][1])*t[2];
        }
        const I alpha=chart.factor.bound();
        cost[0]+=upper(alpha,ceiling(ll));
        cost[1]+=upper(alpha,upper(G.bound(),ceiling(uw))+ceiling(yz));
        for(int i=0;i<4;i++) {
            defect[i]+=upper(time_norm,cost[i]);
            REQUIRE(defect[i]>=0 && defect[i]<CAP);
        }
    }
};
} // namespace replay
```

### File `verification/second/terminal.hpp`

```cpp
// Validate a proposed time correction and bound its displacement. The
// tube is found by monotone iteration. The last strict test alone matters.
#pragma once
#include "comparison.hpp"

namespace replay {
struct EventDisc {
    Vector velocity{},acceleration{};
    I jerk=0;

    EventDisc(const Chart& c,const State& x,const State& dx,I radius) {
        REQUIRE(radius>0);
        const auto location=enclosure(x), speed=enclosure(dx);
        Vector original=size(speed);
        velocity=original;
        for(int iter=0;iter<256;iter++) {
            DiscState state=location;
            for(int i=0;i<4;i++) state[i].rad+=upper(radius,velocity[i]);
            auto jacobian=c.jac(state,true);
            Matrix bound;
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) bound[i][j]=jacobian[i][j].bound();
            acceleration=action(bound,velocity);
            DiscState derivative=speed;
            bool strict=true;
            Vector next{};
            for(int i=0;i<4;i++) {
                derivative[i].rad+=upper(radius,acceleration[i]);
                next[i]=derivative[i].bound()+1;
                strict=strict && next[i]<=velocity[i];
            }
            if(!strict) { velocity=next; continue; }
            // F''[F,F]+J(JF) in the stationary coordinate.
            Ball z=scalar(2)*c.factor*(G*derivative[0]*derivative[3]-derivative[1]*derivative[2]);
            for(int k=0;k<4;k++) {
                Ball v;
                for(int j=0;j<4;j++) v=v+jacobian[k][j]*derivative[j];
                z=z+jacobian[1][k]*v;
            }
            jerk=z.bound();
            return;
        }
        REQUIRE(false);
    }
};

struct Validation {
    Chart law;
    State x;
    Poly clock;
    ErrorHull hull;
    I room=0, guard=0;

    Validation(int group,const Box& box,bool relative)
        :law(group,box,relative),x(law.start),hull(x) {}
    void advance(const Poly& dt) {
        REQUIRE(dt.error==0);
        clock+=dt;
        REQUIRE(clock.image().bottom()>0);
        Expansion expansion(law,x,dt);
        auto h=dt.image();
        LinearBounds b(law,expansion.tube,h);
        hull.carry(b,expansion.defect,upper(law.factor.bound(),h.bound()));
        x=expansion.finish;
    }
    State finish(I radius) {
        REQUIRE(radius>0 && radius<U);
        REQUIRE(clock.error==0);
        clock.error=radius;
        REQUIRE(clock.image().bottom()>(law.group==0 ? U : 0));
        REQUIRE(clock.image().top()<40*U);
        for(int i=0;i<4;i++) {
            REQUIRE(x[i].error==0);
            x[i].error=hull.width[i];
        }
        State f=law.rhs(x);
        const I a=f[1].image().bound();
        const I m=-law.slope(x,f).top();
        REQUIRE(m>0);
        EventDisc enclosure(law,x,f,radius);
        I lower=m-upper(radius,enclosure.jerk);
        REQUIRE(lower>0);
        room=floor_product(radius,lower)-a;
        REQUIRE(room>0);
        for(int i=0;i<4;i++) x[i].error+=upper(radius,enclosure.velocity[i]);
        if(law.group==0) {
            I length=ceil_small(U,500);
            State g=law.rhs(x);
            EventDisc tube(law,x,g,length);
            guard=-law.slope(x,g).top()-upper(length,tube.jerk);
            REQUIRE(guard>0);
        }
        return law.read(x);
    }
};
} // namespace replay
```

### File `verification/second/verify.cpp`

```cpp
// The only inputs are untrusted schedules, chart choices, cells and
// proposed correction radii. Send back all 355 output integers per cell
// so the caller can compare the actual results, including the centers.
#include "terminal.hpp"
#include <fstream>
using namespace replay;

static I number(std::istream& f) {
    std::string s;
    REQUIRE(bool(f>>s));
    return numeral(s);
}
static void output(const Poly& p) {
    REQUIRE(p.error>=0);
    std::cout << ' ' << digits(p.error);
    for(I x:p.a) std::cout << ' ' << digits(x);
}
int main(int argc,char** argv) {
    std::ios::sync_with_stdio(false);
    int line=0, step=0;
    try {
        REQUIRE(argc==2);
        std::ifstream path(argv[1]);
        REQUIRE(bool(path));
        int group;
        while(std::cin>>group) {
            ++line;
            int id, n, relative;
            Box box, labels;
            for(auto& u:box) REQUIRE(bool(std::cin>>u));
            I r=number(std::cin);
            REQUIRE(bool(path>>id));
            for(auto& u:labels) REQUIRE(bool(path>>u));
            REQUIRE(group==id && box==labels);
            REQUIRE(bool(path>>n>>relative));
            REQUIRE(0<n && n<=1000 && (relative==0 || relative==1));
            Validation task(group,box,bool(relative));
            for(step=0;step<n;step++) {
                Poly h;
                int terms;
                REQUIRE(bool(path>>terms));
                REQUIRE(terms>=0 && terms<=count);
                for(int i=0;i<terms;i++) h.a[i]=number(path);
                task.advance(h);
            }
            auto reply=task.finish(r);
            std::cout << n << ' ' << digits(task.room) << ' ' << digits(task.guard);
            for(const auto& p:reply) output(p);
            output(task.clock);
            std::cout << '\n' << std::flush;
        }
        std::string token;
        REQUIRE(std::cin.eof() && !(path>>token) && path.eof());
    } catch (const std::exception& e) {
        std::cerr << "REJECT at cell " << line << ", step " << step << " in "
                  << (argc>=2 ? argv[1] : "") << " / " << e.what() << '\n';
        return 2;
    }
}
```

### File `verification/second/verify.py`

```python
"""Cross-check every validated integration against the first exported result.

Inputs must already have been checked with verification/output_audit.py.
The independent binary reads the cell, the chart choice, time increments
and the proposed time-correction radius. It never receives any computed
flow coefficient or error bound for a state variable.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

if not __debug__:
    raise RuntimeError("Enable assertions.")

def validate(arg):
    data,schedule,binary = arg
    group,j = map(int,data.stem.split('-'))
    digest = sha256()
    cells = steps = tight = 0
    worst = largest = 0
    room = guard = None
    proc = subprocess.Popen([str(binary),str(schedule)],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    try:
        with data.open() as inp:
            for i,line in enumerate(inp):
                _,box,models,n = json.loads(line)
                args = (' '.join(map(str,[group,*box,models[4][0]]))+'\n').encode('ascii')
                proc.stdin.write(args)
                proc.stdin.flush()
                line2 = proc.stdout.readline()
                words = list(map(int,line2.split()))
                assert len(words)==3+5*71, (group,j,i,len(words))
                assert words[0]==n and words[1]>0 and (words[2]>0 if group==0 else words[2]==0)
                room = words[1] if room is None else min(room,words[1])
                guard = words[2] if guard is None else min(guard,words[2])
                for k,(rad,coeff) in enumerate(models):
                    pos = 3+71*k
                    calculated = words[pos+1:pos+71]
                    if calculated!=coeff:
                        changed = [(p,a,b) for p,(a,b) in enumerate(zip(calculated,coeff,strict=True)) if a!=b]
                        raise ValueError((group,j,i,k,"polynomial",changed[:5]))
                    r = words[pos]
                    assert 0<=r<=rad, (group,j,i,k,"radius",r,rad)
                    if k==4:
                        assert r==rad
                    else:
                        tight += int(r<rad)
                        worst = max(worst,-(-(10**12*r)//rad) if rad else 0)
                        largest = max(largest,rad-r)
                digest.update(args)
                digest.update(line2)
                cells += 1
                steps += n
        proc.stdin.close()
        assert proc.stdout.read()==b"" and proc.wait()==0
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
    assert cells>0
    return dict(group=group,index=j,flow=cells,steps=steps,tighter=tight,room=room,
                guard=guard,ratioCeil=worst,maxSaved=largest,digest=digest.hexdigest())

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('schedules',type=Path)
    parser.add_argument('verifier',type=Path)
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--group',type=int,choices=range(5))
    parser.add_argument('--index',type=int)
    args = parser.parse_args()
    jobs = []
    for src in sorted(args.source.glob('?-??.jsonl')):
        g,j = map(int,src.stem.split('-'))
        if args.group is not None and g!=args.group:continue
        if args.index is not None and j!=args.index:continue
        schedule = args.schedules/(src.stem+'.paths')
        assert schedule.is_file(),schedule
        jobs.append((src,schedule,args.verifier.resolve()))
    assert jobs
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = []
        for record in pool.map(validate,jobs):
            print(json.dumps(record,separators=(',',':')),flush=True)
            rows.append(record)
    counts = [sum(r[name] for r in rows) for name in ['flow','steps','tighter']]
    if args.group is not None or args.index is not None:
        print("PARTIAL",len(jobs),"jobs",*counts)
        return
    assert len(rows)==115 and counts[:2]==[30406,1911518]
    print("PASS 30,406 returns, 1,911,518 steps, 10,642,100 coefficients, "
          "30,406 equal clock radii and 121,624 bounded output radii.")
    print("Strictly smaller output radii",counts[2])
    print("Ratio ceiling in 1e-12 units",max(r["ratioCeil"] for r in rows))
    print("Minimum Newton slack in grid units",min(r["room"] for r in rows))
    print("Minimum slope guard in grid units",min(r["guard"] for r in rows if r["group"]==0))

if __name__=="__main__":
    main()
```

### File `verification/native/Check.lean`

```lean
import AASFast
/- A numerical test driver. This module has no role in the proof.
   Input is the group, job, side and eight box endpoints, followed by
   five expected models. They are used only for the final comparison.
   Both the time predictor and the flow are computed from the cell. -/
open AGlob.Basin.Peak
open AGlob.Basin.Peak.Exclusion
open Exclusion.FinalCheck Exclusion.FinalCheck.Checks

def chartFor (g : ℕ) (C : Cell) : Kind :=
  if g = 3 then .minimum else if g = 4 then .up else peakKind (small C)

def expectedAt (a : Array ℤ) (i : ℕ) : PM :=
  let n := 11+71*i
  ⟨fun j => (a[n+1+j.val]?).getD 0,(a[n]?).getD 0⟩

def exactOutputs (a : Array ℤ) (x : Fast.Result) :=
  equalPM x.out.a (expectedAt a 0) && equalPM x.out.s (expectedAt a 1) &&
    equalPM x.out.t (expectedAt a 2) && equalPM x.out.ratio (expectedAt a 3) &&
    equalPM x.trip.T (expectedAt a 4)

def passes (a : Array ℤ) (g j side : ℕ) (C : Cell) (v : Proposal) (x : Fast.Result) : Bool :=
  if g = 0 then
    Fast.core ⟨C,expectedAt a 4,expectedAt a 0,expectedAt a 1,expectedAt a 2⟩ v (small C) x
  else if g = 1 then
    match rows[j]? with
    | none => false
    | some row => Fast.fits x (if side = 0 then belowLimit row else aboveLimit row)
  else if g = 2 then
    match Plans.jobs[j]? with
    | none => false
    | some job => Fast.fits x (transferLimit job)
  else
    let T := if g = 3 then minima else upwardLimits
    T.any fun u => starts u C && Fast.fits x u

def showStep (h : Grid.Terms) : String :=
  String.intercalate " " ((List.finRange 70).map fun i => toString (h i))

def main (args : List String) : IO UInt32 := do
  let some data := args.mapM String.toInt? | return 2
  let a := data.toArray
  if a.size != 366 then return 3
  let g := a[0]!.toNat
  let j := a[1]!.toNat
  let side := a[2]!.toNat
  if g > 4 || side > 1 then return 4
  let C := cell a[3]! a[4]! a[5]! a[6]! a[7]! a[8]! a[9]! a[10]!
  let k := chartFor g C
  let big := g == 0
  let v := Fast.generate C k big
  let x := Fast.review v C k big
  let p := passes a g j side C v x
  let e := exactOutputs a x
  let s := match k with
    | .scaled | .minimum => 1
    | .plain | .up => 0
  IO.println s!"{v.ps.length} {s} {x.ok} {p} {e}"
  for h in x.trip.ts.reverse do IO.println (showStep h)
  if !x.ok || !p || !e then return 1
  return 0
```

### File `verification/native/Frames.lean`

```lean
import AASStream
/- Execute every test in Frame.evaluate, starting with the raw end models.
   Additional comparisons to both the input models of the two verifiers
   and the reference readouts. The transport itself is checked separately.
   Use --list to print the noncontracting part of Request.all. -/
open AGlob.Basin.Peak
open AGlob.Basin.Peak.Exclusion
open Exclusion.FinalCheck Exclusion.FinalCheck.Checks

def expectedAt (a : Array ℤ) (i : ℕ) : PM :=
  let n := 11+71*i
  ⟨fun j => (a[n+1+j.val]?).getD 0,(a[n]?).getD 0⟩

def exactOutputs (a : Array ℤ) (x : Fast.Result) :=
  equalPM x.out.a (expectedAt a 0) && equalPM x.out.s (expectedAt a 1) &&
    equalPM x.out.t (expectedAt a 2) && equalPM x.out.ratio (expectedAt a 3) &&
    equalPM x.trip.T (expectedAt a 4)

def exactInputs (a : Array ℤ) (x : BVec) (s : System) (centered : Bool) :=
  s.centered == centered &&
    decide (∀ i : Fin 4, equalPM (x i).out (expectedAt a (5+i.val)) = true ∧
                         equalPM (s.center i).out (expectedAt a (9+i.val)) = true) &&
    equalPM s.weight.out (expectedAt a 13) && equalPM s.shiftB.out (expectedAt a 14)

def requested (a : Array ℤ) (g j side : ℕ) (C : Cell) : Option Request :=
  if g = 0 then
    some (.inner ⟨C,expectedAt a 4,expectedAt a 0,expectedAt a 1,expectedAt a 2⟩)
  else if g = 1 then
    (rows[j]?).map fun u => .send C (if side = 0 then belowLimit u else aboveLimit u)
  else if g = 2 then
    (Plans.jobs[j]?).map fun u => .send C (transferLimit u)
  else if g = 3 then some (.minimum C) else some (.rise C)

def frameEndpoints (C : Cell) : List ℤ :=
  [C.beta.l,C.beta.h,C.amp.l,C.amp.h,C.s.l,C.s.h,C.t.l,C.t.h]

def describe (u : Request) : List ℤ :=
  match u with
  | .inner d => 0 :: frameEndpoints d.cell
  | .send C q => [1] ++ frameEndpoints C ++ [(q.beta:ℤ),q.al,q.ah,q.s,q.t,q.rl,q.rh]
  | .minimum C => 3 :: frameEndpoints C
  | .rise C => 4 :: frameEndpoints C

def numbers (s : String) : IO (Array ℤ) := do
  let some L := (s.trimAscii.toString.splitOn " ").mapM String.toInt?
    | throw (IO.userError "Malformed input")
  return L.toArray

def schedule (src : IO.FS.Stream) (n : ℕ) : IO (List Grid.Terms) := do
  let mut ts : List Grid.Terms := []
  for _ in [:n] do
    let l ← numbers (← src.getLine)
    if l.size = 0 || l[0]! < 0 || l[0]! > 70 || l[0]!.toNat + 1 != l.size then
      throw (IO.userError "Incorrect time vector")
    let h : Grid.Terms := fun i => (l[i.val+1]?).getD 0
    ts := h :: ts
  return ts

def process (src : IO.FS.Stream) (a : Array ℤ) : IO Bool := do
  if a.size != 1362 then return false
  let g := a[0]!.toNat
  let j := a[1]!.toNat
  let side := a[2]!.toNat
  let n := a[1360]!.toNat
  if g > 4 || side > 1 || n < 1 || n > 1000 then return false
  let centered := a[1361]! == 1
  let C := cell a[3]! a[4]! a[5]! a[6]! a[7]! a[8]! a[9]! a[10]!
  let some u := requested a g j side C | return false
  let ts ← schedule src n
  let y := SinglePass.cache (fun i => expectedAt a (15+i.val))
  let q : Frame := ⟨ts,y.get,(expectedAt a 4).r⟩
  let d := StreamCheck.showOne q u
  let z := d.1.result
  let b := exactInputs a d.1.start d.1.system centered
  let p := d.2
  let e := exactOutputs a z
  IO.println s!"{g} {j} {side} {n} {b} {z.ok} {p} {e}"
  (← IO.getStdout).flush
  return b && z.ok && p && e

def main (args : List String) : IO UInt32 := do
  if args == ["--list"] then
    for v in Request.outer do
      IO.println (String.intercalate " " ((describe v).map toString))
    return 0
  let src ← IO.getStdin
  let mut count := 0
  repeat
    let s ← src.getLine
    if s.isEmpty then break
    let ok ← process src (← numbers s)
    if !ok then return 1
    count := count+1
  if count == 0 then return 2
  return 0
```

### File `verification/native/Once.lean`

```lean
import AASGuard
/- A numerical test driver. This module has no role in the proof.
   Input is the group, job, side and eight box endpoints, followed by
   five expected models. They are used only for the final comparison.
   Both the time predictor and the flow are computed from the cell. -/
open AGlob.Basin.Peak
open AGlob.Basin.Peak.Exclusion
open Exclusion.FinalCheck Exclusion.FinalCheck.Checks

def chartFor (g : ℕ) (C : Cell) : Kind :=
  if g = 3 then .minimum else if g = 4 then .up else peakKind (small C)

def expectedAt (a : Array ℤ) (i : ℕ) : PM :=
  let n := 11+71*i
  ⟨fun j => (a[n+1+j.val]?).getD 0,(a[n]?).getD 0⟩

def exactOutputs (a : Array ℤ) (x : Fast.Result) :=
  equalPM x.out.a (expectedAt a 0) && equalPM x.out.s (expectedAt a 1) &&
    equalPM x.out.t (expectedAt a 2) && equalPM x.out.ratio (expectedAt a 3) &&
    equalPM x.trip.T (expectedAt a 4)

def passes (a : Array ℤ) (g j side : ℕ) (C : Cell) (v : Proposal) (x : Fast.Result) : Bool :=
  if g = 0 then
    SinglePass.protectedCore ⟨C,expectedAt a 4,expectedAt a 0,expectedAt a 1,expectedAt a 2⟩ v (small C) x
  else if g = 1 then
    match rows[j]? with
    | none => false
    | some row => Fast.fits x (if side = 0 then belowLimit row else aboveLimit row)
  else if g = 2 then
    match Plans.jobs[j]? with
    | none => false
    | some job => Fast.fits x (transferLimit job)
  else
    let T := if g = 3 then minima else upwardLimits
    T.any fun u => starts u C && Fast.fits x u

def showStep (h : Grid.Terms) : String :=
  String.intercalate " " ((List.finRange 70).map fun i => toString (h i))

def main (args : List String) : IO UInt32 := do
  let some data := args.mapM String.toInt? | return 2
  let a := data.toArray
  if a.size != 366 then return 3
  let g := a[0]!.toNat
  let j := a[1]!.toNat
  let side := a[2]!.toNat
  if g > 4 || side > 1 then return 4
  let C := cell a[3]! a[4]! a[5]! a[6]! a[7]! a[8]! a[9]! a[10]!
  let k := chartFor g C
  let big := g == 0
  let answer := SinglePass.evaluate C k big
  let v := answer.1
  let x := answer.2
  let p := passes a g j side C v x
  let e := exactOutputs a x
  let s := match k with
    | .scaled | .minimum => 1
    | .plain | .up => 0
  IO.println s!"{v.ps.length} {s} {x.ok} {p} {e}"
  for h in x.trip.ts.reverse do IO.println (showStep h)
  if !x.ok || !p || !e then return 1
  return 0
```

### File `verification/native/build.py`

```python
"""Compile the per-cell numerical tests using the pinned Lean compiler.

Run from the archive root after the Mathlib cache step. The first
argument is a new build directory. We compile the generic definitions
only. We leave the fixed 585-record list and the theorems instantiating
it to the separate kernel replay. The program accepts a cell on its
command line and recomputes all stages. No foreign functions are used.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import re
import shlex
import subprocess
import time

if not __debug__:
    raise RuntimeError("Enable assertions.")

root=Path(__file__).resolve().parents[2]
src=root/'results'
bio=root/'biology'
base='AASPeakTests AASFlow AASAnalytic AASEventTests AASGrid AASLines AASCoverTests AASLocalTests'.split()
extra=('AASModel AASCharts AASOutputs AASReduction AASExtrema AASProgram AASReturn '
       'AASMatrix AASSeries AASRun AASReplay AASCalculation AASFast AASSingle AASGuard AASBoundary AASStream').split()

def generic(mod):
    # All arithmetic and all per-step verification definitions are kept.
    s=(src/(mod+'.lean')).read_text()
    if mod in base:return s
    s=s.replace('import AASLocal\n','import AASLocalTests\n')
    if mod=='AASOutputs':
        s,n=re.subn(r'(import AASRecords[0-7]\n)+','import AASModel\n',s)
        assert n==1
    s=s.split('\nnamespace AGlob.Basin.Peak.Exclusion.FinalCheck.Data\n')[0]
    s=s.split('\nnamespace AGlob.Basin\n')[0]
    s=s.split('\nnamespace AGlob.Basin.Peak\n')[0]
    if mod=='AASCalculation':s=s[:s.rindex('\nnamespace AGlob.Basin.Peak.Exclusion.FinalCheck\n')]
    assert 'Data.exports' not in s
    return s

def libraries(prefix,build,modules,jobs):
    # Compile cached Lean-generated C files in the dependencies of the
    # actual imports, leaving the Lake packages themselves unchanged.
    deps=build/'deps'
    deps.mkdir()
    ir={'.'.join(f.relative_to(d).with_suffix('').parts):f
        for d in (bio/'.lake/packages').glob('*/.lake/build/ir') for f in d.rglob('*.c')}
    used={}
    def collect(name):
        if name in used:return
        if name not in ir:
            if name.split('.')[0] not in {'Lean','Init','Lake','Std'}:
                raise RuntimeError(f"No cached C source for {name}. Run lake exe cache get.")
            return
        used[name]=p=ir[name]
        with p.open() as f:
            f.readline()
            assert f.readline().startswith('// Module:')
            imports=f.readline()
            assert imports.startswith('// Imports:')
            for u in re.findall(r'\bimport (?:all )?(\S+)',imports):collect(u)
    for code in modules.values():
        for n in re.findall(r'^import (Mathlib[^\s]+)',code,re.M):collect(n)
    print('Dependencies',len(used),flush=True)
    (build/'modules.txt').write_text('\n'.join(sorted(used))+'\n')
    flags=shlex.split(subprocess.check_output([prefix/'bin/leanc','--print-cflags'],text=True))
    flags+=['--sysroot',str(prefix),'-nostdinc','-isystem',str(prefix/'include/clang')]
    def compile_c(k):
        obj=deps/(k+'.o')
        opt='-O2' if k.startswith(('Mathlib.Data.','Mathlib.Algebra.BigOperators.','Mathlib.Algebra.Group.')) else '-O0'
        subprocess.run([prefix/'bin/clang',*flags,opt,'-c',ir[k],'-o',obj],check=True)
        return obj
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        objects=list(pool.map(compile_c,sorted(used)))
    subprocess.run([prefix/'bin/llvm-ar','rcs',build/'deps.a',*objects],check=True)

def compile_lean(build,prefix,mod,text,level):
    f=build/(mod+'.lean')
    c=build/(mod+'.c')
    obj=build/(mod+'.o')
    f.write_text(text)
    print(f'{mod} {sha256(text.encode()).hexdigest()}',flush=True)
    with (build/(mod+'.log')).open('w') as log:
        subprocess.run([prefix/'bin/lean','-j1','--trust=0','-DautoImplicit=false',
                        '-DrelaxedAutoImplicit=false','-o',mod+'.olean','-c',mod+'.c',f.name],
                       cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
    subprocess.run([prefix/'bin/leanc',level,'-c',c.name,'-o',obj.name],cwd=build,check=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('build',type=Path)
    parser.add_argument('--jobs',type=int,default=2)
    args=parser.parse_args()
    build=args.build.resolve()
    build.mkdir(parents=True,exist_ok=False)
    start=time.monotonic()
    prefix=Path(subprocess.check_output(['lean','--print-prefix'],text=True,cwd=bio).strip())
    leanpath=subprocess.check_output(['lake','env','printenv','LEAN_PATH'],text=True,cwd=bio).strip()
    os.environ['LEAN_PATH']=str(build)+':'+':'.join(str((bio/f).resolve()) for f in leanpath.split(':') if f)
    modules={m:generic(m) for m in base+extra}
    libraries(prefix,build,modules,args.jobs)
    for m,text in modules.items():
        level='-O0' if m in base and m not in ('AASGrid','AASLines') else '-O2'
        compile_lean(build,prefix,m,text,level)
    for m in ['Check','Once','Frames']:
        compile_lean(build,prefix,m,(Path(__file__).parent/(m+'.lean')).read_text(),'-O2')
        subprocess.run([prefix/'bin/leanc',*(name+'.o' for name in base+extra+[m]),'deps.a','-o',m],
                       cwd=build,check=True)
    print('PASS built all three test programs, seconds',int(time.monotonic()-start))

if __name__=='__main__':main()

```

### File `verification/native/check_logs.py`

```python
"""Verify the coverage and all reported digests of the direct Lean runs.

Accepts separate logs from the three tests or a single --mode both run.
Does not rerun Lean. Run replay.py to evaluate the functions themselves.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions.")

root=Path(__file__).resolve().parents[2]
replay=runpy.run_path(str(Path(__file__).with_name('replay.py')))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('models',type=Path)
    parser.add_argument('schedules',type=Path)
    parser.add_argument('logs',nargs='*',type=Path)
    parser.add_argument('--mode',choices=['core','outer','remaining','extreme','both'],default='both')
    parser.add_argument('--partial',action='store_true',help='check only the finished subset')
    args=parser.parse_args()
    if not args.logs:
        assert args.mode=='both'
        args.logs=[root/f'logs/native-{x}.log' for x in ('core','outer','remaining')]
    tags=replay['subset'](args.models,args.mode)
    expected=replay['records'](args,tags)
    seen=set()
    counts=Counter()
    steps=Counter()
    for path in args.logs:
        paths=sorted(path.glob('?-??-?????.json')) if path.is_dir() else [path]
        for f in paths:
            n=0
            lines=f.read_text().splitlines()
            if not path.is_dir():
                assert lines[-1]==f'PASS {len(lines)-1} returns with all time polynomials, correction radii, five complete output models and acceptance bits.'
                lines.pop()
            for l in lines:
                row=json.loads(l)
                tag=row['group'],row['job'],row['cell']
                assert tag in expected and tag not in seen,tag
                assert row==replay['expected'](tag,expected[tag]),tag
                seen.add(tag)
                counts[tag[0]]+=1
                steps[tag[0]]+=row['steps']
                n+=1
            assert n>0
    assert seen
    if not args.partial:assert set(tags)==seen
    print('Group, returns and steps')
    for i in sorted(counts):print(i,counts[i],steps[i])
    if not args.partial and args.mode=='both':
        assert len(seen)==971 and sum(steps.values())==87384
        print('PASS 585 contracting returns, 386 outer returns covering all 103 envelopes, '
              '87,384 time increments and 4,855 complete models.')
    else:
        print('Matched',len(seen),'of',len(tags),'selected returns and',sum(steps.values()),'time increments.')
if __name__=='__main__':main()
```

### File `verification/native/frames.py`

```python
"""Evaluate Request.passed in compiled Lean for every retained leaf.

Requires audited output and transport files. Run records.py and
output_audit.py first. The compiled driver is deliberately separate
from the Lean proof. It makes no axiom out of the computation.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

if not __debug__:
    raise RuntimeError("Enable assertions.")

root=Path(__file__).resolve().parents[2]

def coverage(a):
    table=json.loads((root/'logs/extrema.json').read_text())
    caps={(g,j,s):tuple(coords) for g,j,s,n,*coords in table}
    assert len(caps)==103
    actual=subprocess.check_output([str(a.program),'--list'])
    enum=Counter(tuple(map(int,l.split())) for l in actual.splitlines())
    data=Counter()
    for f in sorted(a.models.glob('?-??.jsonl')):
        g,j=map(int,f.stem.split('-'))
        if g==0:continue
        with f.open() as inp:
            for l in inp:
                s,box,_,_=json.loads(l)
                info=() if g>=3 else caps[g,j,s]
                data[(g if g>=3 else 1,*(v*10**12 for v in box),*info)]+=1
    assert sum(data.values())==29821
    if data!=enum:
        raise ValueError((list((data-enum).items())[:3],list((enum-data).items())[:3]))
    print('PASS 29,821 outer requests including matching envelopes and multiplicities.',
          sha256(actual).hexdigest(),flush=True)

def frames(inp):
    a,path=inp
    g,j=map(int,path.stem.split('-'))
    save=a.save/(path.stem+'.json') if a.save else None
    if save and save.exists():return json.loads(save.read_text())
    digest=sha256()
    cells=steps=0
    prog=subprocess.Popen([str(a.program)],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    try:
        with path.open() as data,(a.raw/(path.stem+'.raw')).open() as raw, \
                (a.schedules/(path.stem+'.paths')).open('rb') as clock:
            for i,line in enumerate(data):
                side,box,models,n=json.loads(line)
                column=raw.readline().split()
                rawvals=list(map(int,column[:15]))
                assert len(column)==15+14*71 and rawvals[:9]==[g,*box] and rawvals[9]==n
                assert rawvals[:9]==list(map(int,clock.readline().split()))
                assert rawvals[9:11]==list(map(int,clock.readline().split()))
                assert rawvals[10] in (0,1) and side in (0,1)
                row=[g,j,side,*box]
                for r,coeff in models:
                    assert len(coeff)==70 and r>=0
                    row.extend([r,*coeff])
                words=list(map(str,row))+column[15:]+column[9:11]
                assert len(words)==1362
                header=(' '.join(words)+'\n').encode('ascii')
                chunks=[header]+[clock.readline() for _ in range(n)]
                assert all(x.endswith(b'\n') for x in chunks)
                packet=b''.join(chunks)
                digest.update(packet)
                prog.stdin.write(packet)
                prog.stdin.flush()
                response=prog.stdout.readline()
                want=f'{g} {j} {side} {n} true true true true\n'.encode('ascii')
                if response!=want:
                    raise ValueError((g,j,i,box,want,response))
                digest.update(response)
                cells+=1
                steps+=n
            assert not raw.readline() and not clock.readline()
        prog.stdin.close()
        assert prog.stdout.read()==b'' and prog.wait()==0
    finally:
        if prog.poll() is None:
            prog.terminate()
            prog.wait()
    assert cells>0
    info=dict(group=g,job=j,cells=cells,steps=steps,digest=digest.hexdigest())
    if save:save.write_text(json.dumps(info,separators=(',',':'))+'\n')
    return info

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('models',type=Path)
    parser.add_argument('schedules',type=Path)
    parser.add_argument('raw',type=Path)
    parser.add_argument('program',type=Path)
    parser.add_argument('--save',type=Path,help='optional directory for resuming a partial run')
    parser.add_argument('--list-only',action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--group',type=int,choices=range(5))
    a=parser.parse_args()
    coverage(a)
    if a.list_only:return
    if a.save:a.save.mkdir(parents=True,exist_ok=True)
    jobs=[(a,path) for path in sorted(a.models.glob('?-??.jsonl'))
          if a.group is None or int(path.stem[0])==a.group]
    rows=[]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for record in pool.map(frames,jobs):
            print(json.dumps(record,separators=(',',':')),flush=True)
            rows.append(record)
    counts=[len(rows),sum(x['cells'] for x in rows),sum(x['steps'] for x in rows)]
    if a.group is not None:
        print('PARTIAL',*counts)
        return
    assert counts==[115,30406,1911518]
    print('PASS 30,406 inputs, all 1,911,518 partial clocks, 30,406 endpoint corrections, '
          '585 slope guards, and 152,030 matching final models.')
if __name__=='__main__':main()
```

### File `verification/native/negative.py`

```python
"""Fault-injection tests for the compiled Lean boundary driver."""
import argparse
from pathlib import Path
import json
import subprocess

if not __debug__:raise RuntimeError("Enable assertions.")

def example(a):
    f='0-00'
    with (a.models/(f+'.jsonl')).open() as src:side,box,models,n=json.loads(src.readline())
    with (a.raw/(f+'.raw')).open() as src:column=list(map(int,src.readline().split()))
    with (a.schedules/(f+'.paths')).open() as src:
        assert [0,*box]==column[:9]==list(map(int,src.readline().split()))
        assert column[9:11]==list(map(int,src.readline().split())) and column[9]==n
        h=[list(map(int,src.readline().split())) for _ in range(n)]
    row=[0,0,side,*box]
    for r,coeff in models:row.extend([r,*coeff])
    row.extend(column[15:]+column[9:11])
    assert len(row)==1362 and h[0][0]>0
    return row,h

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for x in ('models','schedules','raw','program'):parser.add_argument(x,type=Path)
    a=parser.parse_args()
    def trial(name,flag=None,idx=None,value=None,clock=False):
        row,h=example(a)
        if idx is not None:row[idx]=value if value is not None else row[idx]+1
        if clock:h[0][1]=-abs(h[0][1])
        inp=('\n'.join(' '.join(map(str,v)) for v in [row]+h)+'\n').encode('ascii')
        r=subprocess.run([str(a.program)],input=inp,stdout=subprocess.PIPE,check=False)
        v=r.stdout.decode('ascii').split()
        assert len(v)==8 and all(x in ('true','false') for x in v[4:]),(name,v)
        if flag is None:
            assert r.returncode==0 and v[4:]==['true']*4
        else:
            assert r.returncode==1 and v[4+flag]=='false',(name,v)
        print(name,*v[4:],flush=True)
    trial('positive control')
    trial('input coefficient',0,12+5*71)
    trial('chart coefficient',0,12+9*71)
    trial('raw endpoint coefficient',3,12+15*71+71,0)
    trial('velocity correction radius zero',1,11+4*71,0)
    trial('output radius',2,11)
    trial('time polynomial coefficient',3,12+4*71)
    trial('chart choice',0,1361,0)
    trial('negative first clock',1,clock=True)
    print('PASS positive control and eight deliberate changes detected.')
if __name__=='__main__':main()
```

### File `verification/native/replay.py`

```python
"""Replay selected returns in compiled Lean. All comparisons are exact.

Run output_audit.py and verify the schedules before using this driver.
The choices of test cells have no role in the soundness argument.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time

if not __debug__:
    raise RuntimeError("Enable assertions.")

root=Path(__file__).resolve().parents[2]
def endpoints(model):
    r,c=model
    s=r+sum(map(abs,c[1:]))
    return c[0]-s,c[0]+s

def subset(folder,mode):
    """Choose one example per noncore job and output envelope, plus all core cells."""
    table=json.loads((root/'logs/extrema.json').read_text())
    all_rows={}
    faces={}
    jobs={}
    selected={}
    core=[]
    for f in sorted(folder.glob('?-??.jsonl')):
        g,j=map(int,f.stem.split('-'))
        if g==0 and mode in ('outer','extreme','remaining') or g>0 and mode=='core':continue
        with f.open() as inp:
            for i,line in enumerate(inp):
                side,box,models,n=json.loads(line)
                tag=g,j,i
                if g==0:
                    core.append(tag)
                    continue
                a,s,t,r=map(endpoints,models[:4])
                values=[box[0],*a,max(map(abs,s)),max(map(abs,t)),*r]
                hits=[]
                for G,J,S,_,*v in table:
                    if g!=G or (g in (1,2) and (J!=j or S!=side)): continue
                    if g>=3 and not (v[0]<=box[0] and v[1]<=a[0]<=a[1]<=v[2] and
                        values[3]<=v[3] and values[4]<=v[4] and v[5]<=r[0]<=r[1]<=v[6]):
                        continue
                    equal=sum(x==y for x,y in zip(values[1:],v[1:],strict=True))
                    priority=(equal,n,-i)
                    key=g,J,S
                    if key not in all_rows or priority>all_rows[key][0]:
                        all_rows[key]=priority,tag
                    for coord,(val,cap) in enumerate(zip(values,v,strict=True)):
                        if val==cap:
                            name=key,coord
                            if name not in faces or priority>faces[name][0]:
                                faces[name]=priority,tag
                    hits.append(priority)
                assert hits,tag
                if (g,j) not in jobs or max(hits)>jobs[g,j][0]:
                    jobs[g,j]=max(hits),tag
    if mode!='core':
        assert len(jobs)==74 and len(all_rows)==103
        selected={t for _,t in list(all_rows.values())+list(jobs.values())}
        assert len(selected)==117 and len(faces)==103*7
        bounds={t for _,t in faces.values()}
        if mode in ('extreme','both'):
            selected |= bounds
        if mode=='remaining':
            selected = bounds-selected
    if mode in ('core','both'):
        assert len(core)==585
    # Cover all four charts early. A strided view is equivalent to sorted order.
    tags=sorted(set(core)|set(selected))
    first=[next(t for t in tags if t[0]==g) for g in sorted({i[0] for i in tags})]
    return first+[t for t in tags if t not in first]

def records(args,tags):
    tags=set(tags)
    result={}
    for g,j in sorted({(x,y) for x,y,_ in tags}):
        f=args.models/f'{g}-{j:02}.jsonl'
        path=args.schedules/f'{g}-{j:02}.paths'
        with f.open() as data,path.open() as times:
            for i,line in enumerate(data):
                tag=g,j,i
                bline=times.readline()
                n,k=map(int,times.readline().split())
                if tag not in tags:
                    for _ in range(n):times.readline()
                    continue
                side,box,models,length=json.loads(line)
                assert list(map(int,bline.split()))==[g,*box] and length==n
                words=[g,j,side,*box]
                for r,coeff in models:
                    assert len(coeff)==70
                    words.extend([r,*coeff])
                assert len(words)==366
                seq=[f'{n} {k} true true true']
                for _ in range(n):
                    h,*cs=map(int,times.readline().split())
                    assert len(cs)==h<=70
                    seq.append(' '.join(map(str,cs+[0]*(70-h))))
                result[tag]=(list(map(str,words)),('\n'.join(seq)+'\n').encode('ascii'),n,k)
            assert times.read()==''
    assert set(result)==tags
    return result

def expected(tag,d):
    args,out,n,k=d
    digest=sha256((' '.join(args)+'\n').encode('ascii')+out).hexdigest()
    return dict(group=tag[0],job=tag[1],cell=tag[2],side=int(args[2]),steps=n,scaled=k,digest=digest)

def check(args,tag,d):
    vals,out,n,k=d
    want=expected(tag,d)
    f=args.save/('%d-%02d-%05d.json'%tag) if args.save else None
    if f and f.exists():
        assert json.loads(f.read_text())==want
    else:
        p=subprocess.run([str(args.check),*vals],stdout=subprocess.PIPE,check=False)
        if p.returncode!=0 or p.stdout!=out:
            a,b=p.stdout.split(),out.split()
            bad=[(i,x,y) for i,(x,y) in enumerate(zip(a,b)) if x!=y]
            raise ValueError((tag,p.returncode,len(a),len(b),bad[:6]))
        if f:f.write_text(json.dumps(want,separators=(',',':'))+'\n')
    return want

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('models',type=Path)
    parser.add_argument('schedules',type=Path)
    parser.add_argument('check',type=Path)
    parser.add_argument('--mode',choices=['core','outer','remaining','extreme','both'],default='both')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--save',type=Path,help='optional directory for resumable results, initially empty')
    parser.add_argument('--limit',type=int)
    parser.add_argument('--show',action='store_true',help='show the task count without evaluating it')
    args=parser.parse_args()
    tags=subset(args.models,args.mode)
    if args.limit:tags=tags[:args.limit]
    d=records(args,tags)
    print('Selected',len(d),'cells,',sum(x[2] for x in d.values()),'steps.',file=sys.stderr,flush=True)
    if args.show:return
    if args.save:args.save.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures=[pool.submit(check,args,t,d[t]) for t in tags]
        try:
            for i,future in enumerate(as_completed(futures),1):
                info=future.result()
                print(i,len(tags),info['group'],info['job'],info['cell'],info['steps'],
                      round(time.monotonic()-start,1),file=sys.stderr,flush=True)
        except BaseException:
            for pending in futures:pending.cancel()
            raise
        for future in futures:print(json.dumps(future.result(),separators=(',',':')))
    print('PASS',len(d),'returns with all time polynomials, correction radii, five complete output models and acceptance bits.')
if __name__=='__main__':main()

```

### File `verification/native/run.sh`

```bash
#!/usr/bin/env bash
# From the archive root after running the second verifier.
# Arguments: models, time schedules, raw directory, Lean build, log directory.
# Prepare the Lean build separately with verification/native/build.py.
set -euo pipefail
cd "$(dirname "$0")/../.."
models=${1:?models directory}
times=${2:?schedules directory}
raw=${3:?new raw directory}
build=${4:?Lean build}
log=${5:?new logs directory}
test -x "$build/Frames"
test -x "$build/Once"
test -d "$models"
test -d "$times"
mkdir -p "$log"
CC=${CXX:-clang++}
JOBS=${JOBS:-2}
args=(--driver-mode=g++ --gcc-install-dir="$(dirname "$(g++ -print-libgcc-file-name)")"
        -stdlib=libstdc++ -isystem "$(g++ -print-file-name=include)" -std=c++20 -O3
        -fsanitize=undefined -fsanitize-trap=all -ftrapv -D_GLIBCXX_ASSERTIONS
        -Wall -Wextra -Wshadow -Wconversion -Wno-sign-conversion)
"$CC" "${args[@]}" verification/native/transport.cpp -lgcc_s -o "$build/transport"
python3 -I verification/native/transport.py "$times" "$raw" "$build/transport" \
    --jobs "$JOBS" > "$log/transport.log"
tail -3 "$log/transport.log"
python3 -I verification/native/frames.py "$models" "$times" "$raw" "$build/Frames" \
    --jobs "$JOBS" > "$log/frames.log"
tail -1 "$log/frames.log"
if [[ ${DIRECT:-0} == 1 ]]; then
    python3 -I verification/native/replay.py "$models" "$times" "$build/Once" \
        --mode both --jobs "$JOBS" > "$log/direct.log"
    python3 -I verification/native/check_logs.py "$models" "$times" "$log/direct.log"
fi
```

### File `verification/native/transport.cpp`

```cpp
// Compare the two independent implementations before any time correction.
// Read a stream of schedule proposals in the format of second/paths.py.
// Emit the exact inputs to the integration and its four raw output models.
// The Lean program independently computes the corrections and the readout.
#include "../second/terminal.hpp"
#include "../../cert/flow.hpp"
using namespace replay;

static void emit(const aas::Model& p) {
    REQUIRE(p.r>=0);
    std::cout << ' ' << digits(p.r);
    for(I z:p.a) std::cout << ' ' << digits(z);
}

int main() {
    std::ios::sync_with_stdio(false);
    int line=0, step=0;
    try {
        int g;
        Box b;
        while(std::cin >> g) {
            ++line;
            for(auto& u:b) REQUIRE(bool(std::cin>>u));
            int n,relative;
            REQUIRE(bool(std::cin>>n>>relative));
            REQUIRE(0<n && n<=1000 && (relative==0 || relative==1));
            aas::Input input(g,b);
            aas::Flight left(input);
            Validation right(g,b,bool(relative));
            REQUIRE(input.field.scaled==right.law.centered);
            auto compare=[](const aas::Model& a,const Poly& z) {
                REQUIRE(a.a==z.a && z.error>=0 && z.error<=a.r);
            };
            for(int i=0;i<4;i++) {
                compare(input.start[i],right.law.start[i]);
                compare(input.field.base[i],right.law.base[i]);
            }
            compare(input.field.alpha,right.law.scale);
            compare(input.field.shift,right.law.source);
            int tighter=0, wider=0, last=0;
            I maxExcess=0;
            for(step=0;step<n;step++) {
                int length;
                REQUIRE(bool(std::cin>>length));
                REQUIRE(length>=0 && length<=count);
                aas::Model h;
                Poly k;
                for(int j=0;j<length;j++) {
                    std::string s;
                    REQUIRE(bool(std::cin>>s));
                    h.a[j]=k.a[j]=numeral(s);
                }
                left.advance(h);
                right.advance(k);
                REQUIRE(left.time.a==right.clock.a);
                for(int i=0;i<4;i++) {
                    REQUIRE(left.x[i].r==0 && right.x[i].error==0);
                    REQUIRE(left.x[i].a==right.x[i].a);
                    const I z=right.hull.width[i], y=left.initial.bound[i];
                    REQUIRE(z>=0 && y>=0);
                    tighter+=z<y;
                    wider+=z>y;
                    maxExcess=std::max(maxExcess,z-y);
                    if(step==n-1) {
                        REQUIRE(z<=y);
                        last+=z<y;
                        left.x[i].r=y;
                    }
                }
            }
            std::cout << g;
            for(auto u:b) std::cout << ' ' << u;
            std::cout << ' ' << n << ' ' << relative << ' ' << tighter << ' ' << wider <<
                ' ' << digits(maxExcess) << ' ' << last;
            for(const auto& p:input.start) emit(p);
            for(const auto& p:input.field.base) emit(p);
            emit(input.field.alpha);
            emit(input.field.shift);
            for(const auto& p:left.x) emit(p);
            std::cout << '\n' << std::flush;
        }
        REQUIRE(std::cin.eof() && line>0);
    } catch (const std::exception& e) {
        std::cerr << "REJECT at cell " << line << ", step " << step << " / " << e.what() << '\n';
        return 2;
    }
}
```

### File `verification/native/transport.py`

```python
"""Compare every step in the two verifiers. Export raw endpoints for Lean."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions.")

def make(arg):
    source,folder,binary,resume = arg
    group,j = map(int,source.stem.split('-'))
    target=folder/(source.stem+'.raw')
    if not resume or not target.exists():
        with source.open('rb') as f, tempfile.NamedTemporaryFile('wb',dir=folder,delete=False) as out:
            subprocess.run([str(binary)],stdin=f,stdout=out,check=True)
        Path(out.name).replace(target)
    cells=steps=tight=wider=extra=last=0
    digest=sha256()
    with target.open('rb') as f,source.open('rb') as paths:
        for record in f:
            data=list(map(int,record.split()))
            assert len(data)==15+14*71
            assert data[:9]==list(map(int,paths.readline().split())) and data[0]==group
            assert data[9:11]==list(map(int,paths.readline().split()))
            n=data[9]
            for _ in range(n):assert paths.readline()
            assert 0<=data[11]<=n*4 and 0<=data[12]<=4*n-data[11]
            assert 0<=data[14]<=4
            cells+=1
            steps+=n
            tight+=data[11]
            wider+=data[12]
            extra=max(extra,data[13])
            last+=data[14]
            digest.update(record)
        assert not paths.read()
    return dict(group=group,job=j,cells=cells,steps=steps,tighter=tight,wider=wider,
                maxExcess=extra,tighterEnd=last,digest=digest.hexdigest())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('schedules',type=Path)
    parser.add_argument('destination',type=Path)
    parser.add_argument('binary',type=Path)
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--resume',action='store_true')
    a=parser.parse_args()
    a.destination.mkdir(parents=True,exist_ok=True)
    jobs=[(s,a.destination,a.binary.resolve(),a.resume)
          for s in sorted(a.schedules.glob('?-??.paths'))]
    assert len(jobs)==115
    rows=[]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for row in pool.map(make,jobs):
            print(json.dumps(row,separators=(',',':')),flush=True)
            rows.append(row)
    counts=[sum(r[k] for r in rows) for k in ('cells','steps','tighter','wider','tighterEnd')]
    assert counts[:2]==[30406,1911518]
    print('PASS 1,911,518 steps, 535,225,040 state coefficients, 133,806,260 clock coefficients.')
    print('Tighter and wider state radii',counts[2],counts[3],'largest excess',max(r['maxExcess'] for r in rows))
    print('Strict improvements at return endpoints before correction',counts[4])
if __name__=='__main__':main()
```

### File `verification/full.py`

```python
"""Reconstruct the combined dependency chain from the compact sources and #18198.

The 34 SHA-256 digests check the final byte streams, including all records.
Each replacement below acts on a half-open range of zero-based lines in a
compact module. The only omitted long prefix was the lower-range base file.
The workspace copy in results/ and the files of #18198 remain untouched.
"""
from pathlib import Path
from hashlib import sha256
if not __debug__: raise RuntimeError("Enable assertions.")
files=[
    ("AAS","onset/AAS.lean","bb8313b2c2e141804bb231de24eb1f3498160f48b6fbe24584265acfce113d2c"),
    ("AASNewton","results/AASPeakTests.lean","83b2ab1f097e2134855e1c1f75c10eb4f595d77e683557caa96c5503ff67a1a7"),
    ("AASFlow","results/AASFlow.lean","fb012517e05a174881eb4bbc2516643429332b0f075cc910306b4cb239b8527e"),
    ("AASAnalytic","results/AASAnalytic.lean","6886dc5dac52456c8bc7b72dda335de4d3f150c9a561f1ffdefcfcaeeffa8039"),
    ("AASEvent","results/AASEventTests.lean","400e8ae1506c384d54fadae62a6e500f50fea430c322047f86901ddd2835c94f"),
    ("AASGrid","results/AASGrid.lean","86799cc4a99cc688558ec0adc1f0461ca337ebd57f387ca69c99819a990cbf23"),
    ("AASLines","results/AASLines.lean","29bee281ce7774cf13edb2c88adbc21acf09e639beb3a8c0a34a4fe77bf49a5c"),
    ("AASCover","results/AASCoverTests.lean","6d8e8433387bfb420df3c4344815faf9387fa8be45437522bed1351ee869f757"),
    ("AASLocal","results/AASLocalTests.lean","c710924d9a104a71e53bf6f9120f78f1160a776e32b4ab6fb490e07d24974bed"),
    ("AASModel","results/AASModel.lean","1672ff429518c9e4e1823f31e8da4c47b68142d7814651f760f937b1a2947155"),
    ("AASRecords0","results/AASRecords0.lean","d64cc48c26de761ff931266b7fa289f1ed3ac73ee5feee2a30654e331e6cb4ef"),
    ("AASRecords1","results/AASRecords1.lean","6a191fe331286bef57de81a93978cdff056dd9331cb74e451ce21d0f3831647d"),
    ("AASRecords2","results/AASRecords2.lean","3f16079bc008501afd0a76d519e9939828d0acb868ac01e59d05787316c3c8d0"),
    ("AASRecords3","results/AASRecords3.lean","4168cea1952e87bb67d2fc0672d80a2444fa712e2855b306eccf41fb9573d00c"),
    ("AASRecords4","results/AASRecords4.lean","28b7feeb52012a9566d50015c248fcb4b50df9af6431f961dc018731502b591c"),
    ("AASRecords5","results/AASRecords5.lean","a342948d21fe2e462e31e66d03922069306b0a0d82e7a150613aa93a0e7d29b0"),
    ("AASRecords6","results/AASRecords6.lean","779a49c495211ff0639b2d6ef50826f12fd7496b2b61fcbbae38e427c9b880a0"),
    ("AASRecords7","results/AASRecords7.lean","d4ad4c24bbdc04626b3169f2a10a16e94677a98aaebd35b4f7653aca38e73905"),
    ("AASOutputs","results/AASOutputs.lean","7ebbe49f6e38534d92188ffcf7a59f52c5f6b695f35985e5b082b30c7e3a5f02"),
    ("AASCharts","results/AASCharts.lean","6d55fdb62b5dcefdf7ecb0cc83503f826f23b290ac073c1db9c290075437f38a"),
    ("AASReduction","results/AASReduction.lean","a8c1287d12631aa4bbda110088749798a88b8f3116c5ce27bec53009a9150c9b"),
    ("AASExtrema","results/AASExtrema.lean","37da7945a75144f964f0398ff2d5df60dfa184889b7c142ad000ee66dd0ddba6"),
    ("AASProgram","results/AASProgram.lean","e29de096b7931f598bb98df27a69b3cb561361f60bfee0fe5bcf0e5683003b17"),
    ("AASReturn","results/AASReturn.lean","e5b14e56869a8bed438a7dc206edfddbfebb038d2594fb7bcbe54069fc9dfe57"),
    ("AASMatrix","results/AASMatrix.lean","1b76c591e18b137b531d6bb26eeed5de3d0f97149a9c9fae670f09f776638636"),
    ("AASSeries","results/AASSeries.lean","b0834b203bf0f1eba47c1cbbb2065941fc82bd5331375b37b61ef1736244e1bf"),
    ("AASRun","results/AASRun.lean","ee22a7e495fa17b6607af9df9174316a6617991ffd67f24d94bddabc893e2e85"),
    ("AASReplay","results/AASReplay.lean","e78c2518bca433cbf4d092bf8e7808cbe8009f6a7b95dcf9131034101b26ebaf"),
    ("AASCalculation","results/AASCalculation.lean","57d3c11bf4851ac7903e3e41e5331c99a0628cf2b7e02edbd47e61b29f41de04"),
    ("AASFast","results/AASFast.lean","c26be1a1722386ce0cf5db82e3b1a61e538d9a6e41c246d5914c18bbf60fb376"),
    ("AASSingle","results/AASSingle.lean","0d05adba85f736348627a5b42dee2239259acd09577b0d77a6c592fc88910fcd"),
    ("AASGuard","results/AASGuard.lean","b340498231af9c1337c3af872819722d1d5b37bad21b6c318ebb7a14aa7b19a9"),
    ("AASBoundary","results/AASBoundary.lean","23231b59efba712ade729a4f429eb85a27ba3c039eef5a3283a59590500fd3b8"),
    ("AASStream","results/AASStream.lean","b326ca9ba8abc0892c56886e8d321bd8505cedae0af253f8b7c3e5c8e9e6d1ee"),
]
edits={
    "AASNewton":[
        (12, 5140, 'import AAS\n'),
        (5929, 5930, 'namespace AGlob.Basin\n'),
        (5931, 5936, 'theorem aas_of_estimates (data : Peak.FlowEstimates) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_local_events data.events\nend AGlob.Basin\n'),
        (5951, 5952, '#print axioms AGlob.Basin.aas_of_estimates\n'),
    ],
    "AASEvent":[
        (10, 11, 'import AASNewton\n'),
        (847, 848, 'namespace AGlob.Basin\n'),
        (849, 854, 'theorem aas_of_certificates (d : Peak.Comparison.VerifiedBoxes) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_estimates d.estimates\nend AGlob.Basin\n'),
        (880, 881, '#print axioms AGlob.Basin.aas_of_certificates\n'),
    ],
    "AASCover":[
        (11, 12, 'import AASEvent\n'),
        (807, 808, 'namespace AGlob.Basin\n'),
        (809, 814, 'theorem aas_of_boxes (d : Peak.Comparison.BoxCertificates) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_certificates d.verified\nend AGlob.Basin\n'),
        (854, 855, '#print axioms AGlob.Basin.aas_of_boxes\n'),
    ],
    "AASLocal":[
        (13, 14, 'import AASCover\n'),
        (16, 170, ''),
        (9826, 9827, 'namespace AGlob.Basin\n'),
        (9828, 9833, 'theorem aas_of_local_checks (d : Peak.Exclusion.LocalCertificates) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_boxes d.boxes\nend AGlob.Basin\n'),
        (9901, 9902, '#print axioms AGlob.Basin.aas_of_local_checks\n'),
    ],
    "AASModel":[
        (8, 9, 'import AASLocal\n'),
    ],
    "AASOutputs":[
        (249, 256, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_transports (d : Pending Data.exports) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_local_events (Data.events d)\nend AGlob.Basin\n'),
        (260, 261, '#print axioms AGlob.Basin.aas_of_transports\n'),
    ],
    "AASCharts":[
        (6, 7, 'import AASLocal\n'),
    ],
    "AASReduction":[
        (133, 140, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_steps (d : Steps Data.exports) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_local_events (Data.steps d)\nend AGlob.Basin\n'),
        (142, 143, '#print axioms AGlob.Basin.aas_of_steps\n'),
    ],
    "AASExtrema":[
        (526, 533, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_integration (d : Integration Data.exports) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_steps d.steps\nend AGlob.Basin\n'),
        (534, 535, '#print axioms AGlob.Basin.aas_of_integration\n'),
    ],
    "AASReturn":[
        (540, 547, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_ledger {L : Checks.Link} (h : Checks.Sound L) (d : Checks.Ledger L Data.exports) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_integration (d.resolve h)\nend AGlob.Basin\n'),
        (548, 549, '#print axioms AGlob.Basin.aas_of_ledger\n'),
    ],
    "AASRun":[
        (296, 303, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_integers (d : Checks.Ledger Checks.IntegerRun Data.exports) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_ledger Checks.sound d\nend AGlob.Basin\n'),
        (304, 305, '#print axioms AGlob.Basin.aas_of_integers\n'),
    ],
    "AASReplay":[
        (197, 204, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_boolean {g : Checks.Provider} (d : Checks.checkAll g Data.exports = true) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_integers (Checks.checked d)\nend AGlob.Basin\n'),
        (205, 206, '#print axioms AGlob.Basin.aas_of_boolean\n'),
    ],
    "AASCalculation":[
        (363, 370, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\ntheorem aas_of_calculation (d : calculation = true) :\n    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_boolean (g:=Checks.Build.generate) d\nend AGlob.Basin\n'),
        (372, 373, '#print axioms AGlob.Basin.aas_of_calculation\n'),
    ],
    "AASBoundary":[
        (218, 220, 'namespace AGlob.Basin\nopen Bio.oncolytic_virotherapy_abernathy_conjecture Peak.Exclusion.FinalCheck\n'),
        (221, 222, 'theorem aas_of_frames {G : Request → Checks.Frame} {L : Link} (h : Sound L)\n'),
        (223, 227, '    ∃ M : ℝ, IsHopfThreshold M ∧\n      (∀ N : ℝ, M ≤ N → N < δ_V → StableRegime N) ∧\n      (∀ N : ℝ, 0 < N → N < M → PartB N) :=\n  aas_of_ledger h (Request.fulfilled m v)\nend AGlob.Basin\n'),
        (228, 229, '#print axioms AGlob.Basin.aas_of_frames\n'),
    ],
}
dest=Path("full")
dest.mkdir()
count=0
for mod,file,digest in files:
    rows=Path(file).read_text().splitlines(keepends=True)
    for i,j,replacement in reversed(edits.get(mod,[])):
        assert 0<=i<=j<=len(rows)
        rows[i:j]=[replacement]
    data="".join(rows).encode("utf8")
    if sha256(data).hexdigest()!=digest:raise ValueError(mod)
    with (dest/(mod+".lean")).open("xb") as f:f.write(data)
    count+=data.count(b"#print axioms ")
    print(digest,mod)
assert count==785 and len(files)==34
print("PASS",len(files),"modules,",count,"axiom reports requested")
```
