# An exact parameter test for the Abernathy–Abernathy–Stevens system

@0thomas with Codex (GPT-6) · 22 December 2026

**The threshold is irrational and can be compared with any rational parameter by just one degree-eight sign test and a cutoff.** This note uses the exact decimal constants of the [question](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture). The proof in Lean uses the same solution convention as [PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10). It also gives both global alternatives at two explicit rational values separated by $10^{-60}$.

## The exact rule

Let $Q$ have the nine integer coefficients in `decision.py`, starting at degree zero. The very same polynomial appears as `AGlob.Basin.Decision.octic` in `AASDecision.lean`. For $0<N<7.41935$,

$$
\begin{aligned}
N<N_0 &\iff N<1/50 \ \text{and}\ Q(N)<0,\\
N=N_0 &\iff N<1/50 \ \text{and}\ Q(N)=0,\\
N>N_0 &\iff N\ge 1/50 \ \text{or}\ Q(N)>0.
\end{aligned}
$$

The guard $N<1/50$ is essential. There is also a zero of $Q$ strictly between $0.09038$ and $0.09039$. Lean proves the positive equilibrium is globally asymptotically stable at that second value. One cannot use a root of the eliminated equation without selecting the physical branch.

For a reduced rational $N=s/t$ with $t>0$, the sign test is just the sign of the integer $\sum_{j=0}^8 a_j s^j t^{8-j}$ where $a_j$ are the coefficients of $Q$. No rounding or numerical root finding is needed.

## Two exact examples

Lean certifies $L<N_0<H$ for

$$
\begin{aligned}
L&=0.000819194611143281390411442705111074770298010020139512823125,\\
H&=0.000819194611143281390411442705111074770298010020139512823126.
\end{aligned}
$$

For nonnegative initial states with $U(0)>0$, at $N=L$ there is a unique nonconstant periodic orbit attracting every solution outside the equilibrium's global stable set. At $N=H$ every such solution converges to the unique positive equilibrium. The theorem `neighbors` has no numerical integration premise. These examples illustrate the unconditional interval results of [#17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md) and [#17544](https://github.com/0thomas/left-to-solve-biology/blob/eec673ecf1b267e872869dccfd190e9e5697f5c1/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-1.md). They make no additional claim of kernel verification for $0<N<0.0008164$.

## How elimination and the sign test work

Write $d=\delta_I$, $f=\delta_V$, $k=\delta_E/c$, $g=\alpha d/f$ and $m=kg$. The equilibrium parametrization of @rdrd111, [PR #502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/502) and desk #6754, has $y=1/b-1\ge0$. Define

$$
D=gm(1+y)^2+g(1+k)(1+y)+1,\qquad A=fmy\big(g(1+y)-d\big).
$$

The parameter is $A/D$. Clearing $D$ from the original Jacobian multiplies the Routh–Hurwitz expression by $D^6$. Call that polynomial $R(y)$. The script `threshold.py` computes it from the principal minors of the original Jacobian. Its constant term is negative and all higher coefficients are positive. Lean uses the equivalent `yRH` identity in `AAS.lean`.

Eliminating $y$ gave the candidate $Q$. No correctness assumption on that elimination is necessary. For $C=2990051625423124000000000000000000$, set $s=CA$ and $t=CD$. The proof expands the polynomial identity

$$
t^2\sum_{j=0}^{8} a_j s^j t^{8-j}=B(y)R(y)
$$

with the explicit degree-eight cofactor `cofactor`. Since $t>0$ this proves $Q(N_0)=0$. Independently, `decision.py` does exact polynomial division and checks every coefficient of this identity.

Put $z=N/(1-50N)$. This is an increasing bijection from $[0,1/50)$ to $[0,\infty)$. In $(1+50z)^8 Q(z/(1+50z))$ all eight nonconstant coefficients are strictly positive. Its sign therefore changes exactly once on this interval, at the known threshold. Larger parameters are above the threshold by the original enclosure.

## Irrationality and algebraic degree

In ascending order, the reduction of $Q$ modulo 11 has coefficients

$$
(4,7,1,0,5,8,1,6,6).
$$

The homogeneous form has only the trivial zero modulo 11. The Lean kernel checks all 121 pairs. For a rational root in lowest terms, numerator and denominator would both be divisible by 11, a contradiction.

**The stronger degree-eight assertion has a separate exact arithmetic proof.** Write $q$ for the reduction of $Q$ over the field of eleven elements. Repeatedly raise $X$ to the eleventh power, taking a polynomial remainder modulo $q$ each time. At iterations four and eight the ascending coefficient vectors are respectively

$$
(8,3,3,5,10,0,9,3),\qquad (0,1,0,0,0,0,0,0).
$$

Subtract $X$ from the fourth iterate. The Euclidean algorithm gives gcd one with $q$. The eighth iterate says that $q$ divides $X^{11^8}-X$. Over the field of eleven elements this last polynomial is square-free, and its irreducible factors are exactly those of degrees dividing eight. Indeed its roots make up the field with $11^8$ elements, and a root of degree $d$ belongs to that field precisely when $d$ divides eight. The gcd test excludes degrees one, two and four. Thus $q$ is irreducible of degree eight. The leading coefficient remains nonzero on reduction and $Q$ is primitive, so Gauss's lemma proves irreducibility over the rationals. Since $Q(N_0)=0$, the threshold has algebraic degree exactly eight.

The script checks these remainders and the gcd. It also checks sign changes across eight pairwise disjoint rational intervals. Thus all eight algebraic conjugates are real. The irreducibility and root count are separate from the Lean proof of irrationality and the comparison theorem.

## What to check in Lean

In `AGlob.Basin.Decision`, `eliminate` is the polynomial certificate, `root` applies it to the model, and `comparison` proves all three equivalences. The theorems `stable` and `cycle` apply the rule to the proved intervals. `projective`, `not_rat`, `irrational` and `rational_test` give the rational comparison. Finally `enclosure`, `width`, `neighbors` and `secondary` check the illustrations above. The only other local module needed is the consolidated `AAS.lean` from [#18198](https://github.com/0thomas/left-to-solve-biology/blob/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md).


## Reproduction

Save this note as `note11.md` in a fresh directory, with a prepared biology checkout at `biology/` or a symlink to one. Use Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` from [the pinned checkout](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5). The three downloads below are earlier immutable notes. The reconstruction uses the earlier proofs as recorded in #18198. It verifies all four source hashes before running the new comparison. Read all code before running it.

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
sums={'AAS.lean': 'bb8313b2c2e141804bb231de24eb1f3498160f48b6fbe24584265acfce113d2c', 'AASDecision.lean': '9fd2563159324f571c1071ab7fa72b31f90f1a8c16e874a65de1b31fb2ddc760', 'threshold.py': '82fc21599b2bba32085525253f2a32ed5b5208b2a9b45cdd596eabf8369a5d8a', 'decision.py': 'b589e6ca4866f975bba2b040fcee2bf629ce64a3dd416b2417d8fd3fa05341ef'}
out=Path('onset')
out.mkdir()
for name,expected in sums.items():
    if name=='AASDecision.lean':
        note=Path('note11.md').read_bytes()
    data=block(name)
    if name=='AAS.lean':
        data=re.sub(br'(?m)^-- Reuse AASGlobal lines (\d+) through (\d+)\n',insert,data)
    digest(name,data,expected)
    target=out/name
    with target.open('xb') as f:f.write(data)
    print(expected,name)
print('All source hashes match.')
PY
python3 -I onset/decision.py 0.00081919461114328139041144 0.00081919461114328139041145 1/1000
```

Run the following in Bash with the Mathlib cache prepared.

```bash
set -eu
src="$PWD/onset"
build=$(mktemp -d)
(
  cd biology
  export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
  for m in AAS AASDecision
  do
    lake env lean -t0 -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false \
      -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
  LEAN_NUM_THREADS=1 lake env leanchecker --fresh --verbose AASDecision
)
```

There should be 75 and 26 axiom reports respectively, using only `propext`, `Classical.choice` and `Quot.sound` or fewer. Independent review of the statements and replay is requested.


### File `AASDecision.lean`

```lean
import Mathlib.NumberTheory.Real.Irrational
import Mathlib.Data.ZMod.Basic
import AAS

/-!
An equation of degree eight and a sign test for the exact AAS threshold.
By @0thomas with Codex (GPT-6). Uses the equilibrium parametrization and
Routh–Hurwitz identity of @rdrd111, desk #6754. No numerical root finder
or integration test enters these proofs.
-/
namespace AGlob.Basin.Decision
open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
set_option format.width 180

/-- The ascending coefficients have greatest common divisor one. -/
def octic (x : ℝ) : ℝ :=
  (-99202762547817152634909787214078136001846270212080703245366725543558548334326382584506271469350646760734032461235675490443193551077805990577325469072461673565741901486310386950201447033209727889745) +
  62106993486324258216691520264825323300701623152098067424353708019085984509092233437726486356292120697738414841822408217196848105802354743025337069903791863426448235755812880770457978389704095629393424*x +
  70386776431014361981140864667455696542546948180911696589175855817087230504794571757642248029280593027602512659023290238125397422938219507613741234247700180981982275623802511383604228686273156579864000000*x^2 +
  2008056978647807557381699620232081698792497389916907642206115449796761489375555157503951114520918758465434042096167438970578542920465276199742755903034696572005509505563812548345087244350000000000000000000*x^3 +
  (-31123739655967755099561521845958201173529674065338638344178158844838322702632208299073038960567932685126111340854061380879811886697585648700076313563516260125838837202858260000000000000000000000000000000000)*x^4 +
  2317420996043251829515187995013997783586200407679843664431522701675487605811759120885091373905829350275296148345088743051236906267783217242522766054687170252500000000000000000000000000000000000000000000000*x^5 +
  (-50880094817880182148048646144834770164873425954844285667563841227086931263688399688738211926706630680405449340439533167329356565903643912500000000000000000000000000000000000000000000000000000000000000000)*x^6 +
  384607432142524135717248592392371959461830910611043596806394120774195925587162383272410472824322775669656436585543820000000000000000000000000000000000000000000000000000000000000000000000000000000000000*x^7 +
  (-672105642745792352723769773243942816944438320986167092998189573726555084921647052499419473538760000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*x^8

def homog (s t : ℝ) : ℝ :=
  (-99202762547817152634909787214078136001846270212080703245366725543558548334326382584506271469350646760734032461235675490443193551077805990577325469072461673565741901486310386950201447033209727889745)*t^8 +
  62106993486324258216691520264825323300701623152098067424353708019085984509092233437726486356292120697738414841822408217196848105802354743025337069903791863426448235755812880770457978389704095629393424*s*t^7 +
  70386776431014361981140864667455696542546948180911696589175855817087230504794571757642248029280593027602512659023290238125397422938219507613741234247700180981982275623802511383604228686273156579864000000*s^2*t^6 +
  2008056978647807557381699620232081698792497389916907642206115449796761489375555157503951114520918758465434042096167438970578542920465276199742755903034696572005509505563812548345087244350000000000000000000*s^3*t^5 +
  (-31123739655967755099561521845958201173529674065338638344178158844838322702632208299073038960567932685126111340854061380879811886697585648700076313563516260125838837202858260000000000000000000000000000000000)*s^4*t^4 +
  2317420996043251829515187995013997783586200407679843664431522701675487605811759120885091373905829350275296148345088743051236906267783217242522766054687170252500000000000000000000000000000000000000000000000*s^5*t^3 +
  (-50880094817880182148048646144834770164873425954844285667563841227086931263688399688738211926706630680405449340439533167329356565903643912500000000000000000000000000000000000000000000000000000000000000000)*s^6*t^2 +
  384607432142524135717248592392371959461830910611043596806394120774195925587162383272410472824322775669656436585543820000000000000000000000000000000000000000000000000000000000000000000000000000000000000*s^7*t +
  (-672105642745792352723769773243942816944438320986167092998189573726555084921647052499419473538760000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*s^8

def den (y : ℝ) : ℝ :=
  42225389973213363736728197591320000 +
  39278043128766155843763813182640000*y +
  42704780975916107035615591320000*y^2

def num (y : ℝ) : ℝ :=
  238860234136229296199796463925565*y +
  316841716733663168734694537460042*y^2

def cofactor (y : ℝ) : ℝ :=
  170269108297521256958461922823396554485899609475822526143518132690691964664255822917750796442627106897324964156045506410873776571067561053158242323117092624120495856608806300175385733032556476986674679900420885956100548786911742740504548825494948357978337718412055329548210146363082346167039976823459213449672153745960925088950874962254726226244433056852062761772146829272803152232448000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 +
  1233399549029186732212642508999967746695357836010381431452634725363923904937627908510469718029278995423211816593972712924519735647579051440624248185050580121131776352903460612629647620919940123105460821592351508131869602906088199536236794777296172532721489747951967360808449847455057328601856783845220890824925106707968286785272277123184150383969689918573431625848755334914186768442982400000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y +
  3702206235427889968371460047970361684444657455617827965720931123975452337226303739693702062329042853301135759978062945598206130355839836995038409977596610225388701327619789105817341577712842851840914202595151563926223918924266513900321097577299873611065744742974867636512644310051185935921521339731456484076186682086152488289050456448952830992970317510705882282953577752467742933175500800000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^2 +
  5959031832042017257386300066309501855181843031602825045935654987709243268382960420884251568527847313135927125500622977014992547708313409269882807631449827441770390674070310913783043246528592078170846903091178506101099601812223360547055822242450124580377504496806801450936484996162278527523447465716791232144516688992142434126280201761033627293057639319329461253649924116823421951567462400000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^3 +
  5516584547356992060455478039603396432421386979466261934081515140260482651330374618737721070434356180126994819112444592694170265640484818526155363169331365669550542172519185890573270492599938885791907803004482113005781824446801483954438217198679323542863330588890900627452234402223543288621522456706428967680645309834884790610590554985478203211118553364776653450353886625205121999437824000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^4 +
  2880627685631295534441716262366590573403874860139512684226304934817913799331383620783874075906454075234155575140712971070929465317222692972328238141930246764808754849170615178183968368689383382358760791074962077003418409423504290623097165876730580427252857741557423464605008884612257874409033026162019191618274223567518562169140136634497372184212167271273325271921888275221566775099392000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^5 +
  734182733084199837995318740418241712836623364371931281328269858522504411536011963829756892550096224854272235240443795591746878847197068532854733941245108476200168461875804536954123427422508885142922291698025920051111218932213007665863110284334632773659397295802275288816116863195764378479433732141918859080278269977659130142331712683383688643937961823071101616904070769211477721507430400000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^6 +
  39217791102979669171977533307367337002958182939166427671185954716337600921027138891961628349554434298273342579857431217229126803481196375216787372038827268576817319922855846950842451712815375484522703201871418351540670144039530549203743373504125302165816089967872630812642856434267324908017827709241199465142763686647573465580297906597227627149043423819309362165756434051208795442380800000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000*y^7 +
  (-10965082651497623011135112531388122553249609130943130426925104115731189723581614861982423191627997818225281783264095782917836771005345293723028455839121075626193173434824359309377617717381616411609443513259074771697817768975711891985617753713431624269692516387186814234100944869849298768230416600629388503764685864985913617426373412581071585882725822410172598397357815146761515800985600000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^8

theorem den_id (y : ℝ) : den y = 2990051625423124000000000000000000 * yl y := by
  unfold den yl mm kk gg dd ee ff
  ring

theorem num_id (y : ℝ) : num y = 2990051625423124000000000000000000 * (ff*mm*y*(gg*(1+y)-dd)) := by
  unfold num mm kk gg dd ee ff
  ring

theorem den_pos {y : ℝ} (h : 0 ≤ y) : 0 < den y := by
  unfold den
  positivity

theorem parameter {b : ℝ} (l : 0 < b) (u : b ≤ 1) :
    nw b = num (yb b) / den (yb b) := by
  have p := den_pos (yb_nn l u)
  have g := lw_pos l.le
  unfold nw
  apply (div_eq_div_iff g.ne' p.ne').mpr
  rw [den_id,num_id]
  unfold yb lw yl
  field_simp
  ring

theorem homogeneous (s t : ℝ) (p : 0 < t) :
    octic (s / t) * t^8 = homog s t := by
  unfold octic homog
  field_simp

theorem eliminate (y : ℝ) :
    homog (num y) (den y) * (den y)^2 = cofactor y * yRH y := by
  rw [y_id]
  unfold homog num den cofactor yPoly
  ring

theorem root {M : ℝ} (m : IsHopfThreshold M) : octic M = 0 := by
  obtain ⟨A,h,z,_,_⟩ := threshold_exists
  rw [threshold_unique m (boundary_hopf h z), parameter h.bpos h.b1.le]
  have p := den_pos (yb_nn h.bpos h.b1.le)
  have e := eliminate (yb A.B)
  rw [(y_zero h.bpos).mpr z,mul_zero,← homogeneous _ _ p] at e
  exact (mul_eq_zero.mp ((mul_eq_zero.mp e).resolve_right (pow_ne_zero 2 p.ne'))).resolve_right
    (pow_ne_zero 8 p.ne')

/-- After x=z/(1+50z) the lifted polynomial has positive nonconstant coefficients. -/
def lifted (z : ℝ) : ℝ :=
  (-99202762547817152634909787214078136001846270212080703245366725543558548334326382584506271469350646760734032461235675490443193551077805990577325469072461673565741901486310386950201447033209727889745) +
  22425888467197397162727605379194068899963115067265786126207017801662565175361680403923977768551861993444801857328138021019570685371232346794406882274807194000151475161288725990377399576420204473495424*z +
  85180030772880651672539211655159090177663277369300370960523982835718226699574006679931079251128289998559575581374635829813270711393597248332196425878955016031637225034295292566750419830344909097869548400*z^2 +
  25690287728149419639655895323873573182830493168191000236019874787120034989200984262185722156724978476052316391770181213377929940499010110558654044063786591981528531259480569495223989586458943899274139760000*z^3 +
  3338711509057021333958898177494102448809867088270720631613144826903317510902063750897830924808621115561111049627743610214634540487890726816609178734593802090005572824612109613051470909200669534171732792500000*z^4 +
  231795791514080217433102211774928829681253626923351924645204781473533908958967892800284484375210035907284618406516971858574100625924334822706838531581155692737313227553603576064546910274099492130519274000000000*z^5 +
  9006498917286484166129167960157063611244267442282110814338060739716659885503042414406895709400885135959634266505303206594491945472890903817134201429495153977269072128890638463409672844881012300978380907500000000*z^6 +
  185355427279400345904364595560445403996071187060055531734477616081393318585876897459293169846687377467585340257425784459021540356664156680009903407986948480532845159143572314895871987515115993247398999500000000000*z^7 +
  1577723345904905578751554206229397982142360276822499314888495494197935170861777932010839508571104944574666477052512695687681582728656339304035992950530211636268515435750161350338333888674614641275145448437500000000*z^8

theorem lift_eq (z : ℝ) (hz : 0 ≤ z) :
    octic (z/(1+50*z)) * (1+50*z)^8 = lifted z := by
  rw [homogeneous _ _ (by positivity)]
  unfold homog lifted
  ring

theorem increasing {x y : ℝ} (p : 0 ≤ x) (q : x < y) : lifted x < lifted y := by
  unfold lifted
  linarith only [q, pow_le_pow_left₀ p q.le 2, pow_le_pow_left₀ p q.le 3,
    pow_le_pow_left₀ p q.le 4, pow_le_pow_left₀ p q.le 5, pow_le_pow_left₀ p q.le 6,
    pow_le_pow_left₀ p q.le 7, pow_le_pow_left₀ p q.le 8]

def z (x : ℝ) : ℝ := x/(1-50*x)

theorem pos {x : ℝ} (lo : 0 ≤ x) (hi : x < 1/50) : 0 ≤ z x :=
  div_nonneg lo (by linarith)

theorem zlt {x y : ℝ} (u : x < y) (hi : y < 1/50) : z x < z y := by
  apply (div_lt_div_iff₀ (by linarith : 0 < 1-50*x) (by linarith : 0 < 1-50*y)).mpr
  linarith

theorem lift_at {x : ℝ} (lo : 0 ≤ x) (hi : x < 1/50) :
    octic x * (1+50*z x)^8 = lifted (z x) := by
  have E : z x/(1+50*z x) = x := by
    have d : 0 < 1-50*x := by linarith
    have e : 0 < 1+50*z x := by have := pos lo hi; positivity
    apply (div_eq_iff e.ne').mpr
    have t : z x * (1-50*x) = x := div_mul_cancel₀ _ d.ne'
    linear_combination t
  simpa only [E] using lift_eq (z x) (pos lo hi)

theorem small {M : ℝ} (m : IsHopfThreshold M) : M < 1/50 := by
  obtain ⟨_,_,u,_,h,_⟩ := aas
  exact (u _ m).trans_lt (h.trans (by norm_num))

theorem below {M x : ℝ} (m : IsHopfThreshold M) (l : 0 ≤ x) (h : x < M) :
    octic x < 0 := by
  have b := small m
  have v := increasing (pos l (h.trans b)) (zlt h b)
  rw [← lift_at l (h.trans b), ← lift_at m.1.le b, root m, zero_mul] at v
  exact neg_of_mul_neg_left v (by positivity)

theorem above {M x : ℝ} (m : IsHopfThreshold M) (l : M < x) (h : x < 1/50) :
    0 < octic x := by
  have b := small m
  have v := increasing (pos m.1.le b) (zlt l h)
  rw [← lift_at m.1.le b, ← lift_at (m.1.trans l).le h, root m, zero_mul] at v
  exact pos_of_mul_pos_left v (by positivity)

theorem comparison {M x : ℝ} (m : IsHopfThreshold M) (l : 0 ≤ x) :
    (x < M ↔ x < 1/50 ∧ octic x < 0) ∧
    (x = M ↔ x < 1/50 ∧ octic x = 0) ∧
    (M < x ↔ 1/50 ≤ x ∨ 0 < octic x) := by
  rcases lt_trichotomy x M with a|a|a
  · have b := a.trans (small m)
    have c := below m l a
    exact ⟨iff_of_true a ⟨b,c⟩,iff_of_false a.ne (fun v => c.ne v.2),
      iff_of_false a.not_gt (fun v => v.elim b.not_ge c.not_gt)⟩
  · subst x
    have c := root m
    exact ⟨iff_of_false (lt_irrefl M) (fun v => c.not_lt v.2),iff_of_true rfl ⟨small m,c⟩,
      iff_of_false (lt_irrefl M) (fun v => v.elim (small m).not_ge c.not_gt)⟩
  · by_cases b : x < 1/50
    · have c := above m a b
      simp [a,a.ne',a.not_gt,c,c.ne',c.not_gt]
    · exact ⟨iff_of_false a.not_gt (fun v => b v.1),iff_of_false a.ne' (fun v => b v.1),
        iff_of_true a (.inl (le_of_not_gt b))⟩

theorem stable {x : ℝ} (l : 0 < x) (u : x < δ_V)
    (test : 1/50 ≤ x ∨ 0 ≤ octic x) : StableRegime x := by
  obtain ⟨M,m,_,_,_,good,_⟩ := aas
  apply good x _ u
  by_contra! h
  obtain ⟨q,r⟩ := (comparison m l.le).1.mp h
  exact test.elim q.not_ge r.not_ge

theorem cycle {x : ℝ} (l : 0.0008164 ≤ x) (u : x < 1/50)
    (test : octic x < 0) : PartB x := by
  obtain ⟨M,m,_,_,_,_,good,_⟩ := aas
  exact good x l ((comparison m (by linarith only [l])).1.mpr ⟨u,test⟩)

/-- Same homogeneous form over any commutative ring. -/
def form {R : Type} [CommRing R] (s t : R) : R :=
  (-99202762547817152634909787214078136001846270212080703245366725543558548334326382584506271469350646760734032461235675490443193551077805990577325469072461673565741901486310386950201447033209727889745)*t^8 +
  62106993486324258216691520264825323300701623152098067424353708019085984509092233437726486356292120697738414841822408217196848105802354743025337069903791863426448235755812880770457978389704095629393424*s*t^7 +
  70386776431014361981140864667455696542546948180911696589175855817087230504794571757642248029280593027602512659023290238125397422938219507613741234247700180981982275623802511383604228686273156579864000000*s^2*t^6 +
  2008056978647807557381699620232081698792497389916907642206115449796761489375555157503951114520918758465434042096167438970578542920465276199742755903034696572005509505563812548345087244350000000000000000000*s^3*t^5 +
  (-31123739655967755099561521845958201173529674065338638344178158844838322702632208299073038960567932685126111340854061380879811886697585648700076313563516260125838837202858260000000000000000000000000000000000)*s^4*t^4 +
  2317420996043251829515187995013997783586200407679843664431522701675487605811759120885091373905829350275296148345088743051236906267783217242522766054687170252500000000000000000000000000000000000000000000000*s^5*t^3 +
  (-50880094817880182148048646144834770164873425954844285667563841227086931263688399688738211926706630680405449340439533167329356565903643912500000000000000000000000000000000000000000000000000000000000000000)*s^6*t^2 +
  384607432142524135717248592392371959461830910611043596806394120774195925587162383272410472824322775669656436585543820000000000000000000000000000000000000000000000000000000000000000000000000000000000000*s^7*t +
  (-672105642745792352723769773243942816944438320986167092998189573726555084921647052499419473538760000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*s^8

theorem projective : ∀ s t : ZMod 11, form s t = 0 → s = 0 ∧ t = 0 := by
  decide +kernel

theorem not_rat (q : ℚ) : octic q ≠ 0 := by
  intro h
  rw [Rat.cast_def] at h
  have hp : (0 : ℝ) < q.den := by exact_mod_cast q.den_pos
  have e := (homogeneous (q.num:ℝ) q.den hp).symm
  rw [h,zero_mul] at e
  have hz : form q.num (q.den : ℤ) = 0 := by
    apply Int.cast_injective (α := ℝ)
    push_cast [form]
    exact e
  have hm := congrArg (fun t : ℤ => (t : ZMod 11)) hz
  change ((form q.num (q.den : ℤ) : ℤ) : ZMod 11) = ((0 : ℤ) : ZMod 11) at hm
  push_cast [form] at hm
  have u := projective q.num q.den hm
  have h1 := Int.natCast_dvd.mp ((ZMod.intCast_zmod_eq_zero_iff_dvd _ 11).mp u.1)
  have h2 := (ZMod.natCast_eq_zero_iff _ 11).mp u.2
  have wrong := Nat.dvd_gcd h1 h2
  rw [q.reduced.gcd_eq_one] at wrong
  norm_num at wrong

theorem irrational {M : ℝ} (m : IsHopfThreshold M) : Irrational M := by
  rintro ⟨q,rfl⟩
  exact not_rat q (root m)

theorem rational_test (q : ℚ) (l : 0 < (q:ℝ)) {M : ℝ} (m : IsHopfThreshold M) :
    (M < (q:ℝ) ↔ 1/50 ≤ (q:ℝ) ∨ 0 < octic q) ∧
    ((q:ℝ) < M ↔ (q:ℝ) < 1/50 ∧ octic q < 0) ∧
    ((q:ℝ) < M ∨ M < (q:ℝ)) :=
  ⟨(comparison m l.le).2.2,(comparison m l.le).1,
    lt_or_gt_of_ne (fun eq => irrational m ⟨q,eq⟩)⟩

def lower : ℝ := 0.000819194611143281390411442705111074770298010020139512823125
def upper : ℝ := 0.000819194611143281390411442705111074770298010020139512823126

/-- A certified open interval one unit wide in the 60th decimal place. -/
theorem enclosure {M : ℝ} (m : IsHopfThreshold M) : lower < M ∧ M < upper := by
  constructor
  · apply (comparison m (show 0 ≤ lower by norm_num [lower])).1.mpr
    norm_num [lower,octic]
  · apply (comparison m (show 0 ≤ upper by norm_num [upper])).2.2.mpr
    right
    norm_num [upper,octic]

theorem width : upper - lower = 1/10^60 := by norm_num [lower,upper]

/-- At the lower endpoint the nonconstant attracting cycle exists. At the
upper endpoint the equilibrium is globally asymptotically stable. -/
theorem neighbors : PartB lower ∧ StableRegime upper := by
  obtain ⟨M,m,_,_,_,s,c,_⟩ := aas
  exact ⟨c _ (by norm_num [lower]) (enclosure m).1,
    s _ (enclosure m).2.le (by norm_num [upper,δ_V])⟩

theorem secondary : ∃ t : ℝ, 0.09038 < t ∧ t < 0.09039 ∧ octic t = 0 ∧
    ¬ IsHopfThreshold t ∧ StableRegime t := by
  have l : 0 < octic 0.09038 := by norm_num [octic]
  have u : octic 0.09039 < 0 := by norm_num [octic]
  have c : Continuous octic := by unfold octic; fun_prop
  obtain ⟨t,a,h⟩ := intermediate_value_Icc' (show (0.09038:ℝ) ≤ 0.09039 by norm_num)
    c.continuousOn (show (0:ℝ) ∈ Set.Icc (octic 0.09039) (octic 0.09038) from ⟨u.le,l.le⟩)
  have b : 0.09038 < t := a.1.lt_of_ne (by rintro rfl; exact l.ne' h)
  have d : t < 0.09039 := a.2.lt_of_ne (by rintro rfl; exact u.ne h)
  refine ⟨t,b,d,h,fun m => ?_,stable (by linarith only [b]) ?_ (.inl (by linarith only [b]))⟩
  · linarith only [b,small m]
  · unfold δ_V
    linarith only [d]

end
end AGlob.Basin.Decision

#print axioms AGlob.Basin.Decision.den_id
#print axioms AGlob.Basin.Decision.num_id
#print axioms AGlob.Basin.Decision.den_pos
#print axioms AGlob.Basin.Decision.parameter
#print axioms AGlob.Basin.Decision.homogeneous
#print axioms AGlob.Basin.Decision.eliminate
#print axioms AGlob.Basin.Decision.root
#print axioms AGlob.Basin.Decision.lift_eq
#print axioms AGlob.Basin.Decision.increasing
#print axioms AGlob.Basin.Decision.pos
#print axioms AGlob.Basin.Decision.zlt
#print axioms AGlob.Basin.Decision.lift_at
#print axioms AGlob.Basin.Decision.small
#print axioms AGlob.Basin.Decision.below
#print axioms AGlob.Basin.Decision.above
#print axioms AGlob.Basin.Decision.comparison
#print axioms AGlob.Basin.Decision.stable
#print axioms AGlob.Basin.Decision.cycle
#print axioms AGlob.Basin.Decision.projective
#print axioms AGlob.Basin.Decision.not_rat
#print axioms AGlob.Basin.Decision.irrational
#print axioms AGlob.Basin.Decision.rational_test
#print axioms AGlob.Basin.Decision.enclosure
#print axioms AGlob.Basin.Decision.width
#print axioms AGlob.Basin.Decision.neighbors
#print axioms AGlob.Basin.Decision.secondary
```

### File `threshold.py`

```python
"""Independent short check for pages 2 and 3. Python standard library only.

With y=1/b-1 form the *original-coordinate* Jacobian J, multiply it
by L(b)/b^2 to clear denominators, and compute characteristic coefficients
by principal minors. Routh-Hurwitz has weight six under this scaling.
The sign pattern and bisection use exact fractions throughout.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod

if not __debug__:
    raise RuntimeError("Enable Python assertions.")


class Poly:
    """Ascending coefficients in y."""
    def __init__(self, *values):
        v = list(map(Q, values))
        while v and v[-1] == 0:
            v.pop()
        self.c = tuple(v)

    def __call__(self, y):
        v = Q(0)
        for a in reversed(self.c):
            v = y*v + a
        return v

    def __add__(self, o):
        v = aspoly(o).c
        small, big = sorted([self.c, v], key=len)
        return Poly(*(a+b for a, b in zip(small, big)), *big[len(small):])

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-a for a in self.c))

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        v = aspoly(o).c
        out = [Q(0)] * (len(self.c) + len(v))
        for i, a in enumerate(self.c):
            for j, b in enumerate(v):
                out[i+j] += a*b
        return Poly(*out)

    __rmul__ = __mul__

    def diff(self):
        return Poly(*(j*a for j, a in enumerate(self.c) if j))


def aspoly(x):
    return x if isinstance(x, Poly) else Poly(x)


def minor(A, indices):
    ans = Poly()
    for perm in permutations(indices):
        inversions = sum(i > j for i, j in combinations(perm, 2))
        ans += (-1)**inversions * prod(A[i][j] for i, j in zip(indices, perm))
    return ans


d, c, e, alpha, f = map(Q, ['3.22581', '13579.6', '1.12903', '30.1451', '7.41935'])
k, g = e/c, alpha*d/f
m = k*g
y = Poly(0, 1)
D = g*m*(1+y)*(1+y) + g*(1+k)*(1+y) + 1
# U, I, E, V and N are numerators with the common denominator D.
E = g*(1+y)-d
U = d*m*(1+y) + d*(1+k) + 1
I = k*E
V = m*(1+y)*E
N = f*m*y*E
for P in [D, U, I, E, V]:
    assert P.c[0] > 0 and min(P.c) >= 0
assert all(not eq.c for eq in (
    D-U-I-E-V, U*V-(E+d*D)*I, c*I-e*E, N+alpha*d*I-f*V))
# N/D increases from zero to f on y >= 0.
assert N(0) == 0 and len(N.c) == len(D.c) and N.c[-1] == f*D.c[-1]
assert min((N.diff()*D - D.diff()*N).c) > 0
J = [
    [D-I-2*U-V-E, -U, -U, -U],
    [V, -E-d*D, -I, U],
    [0, c*D, -e*D, 0],
    [0, alpha*d*D, 0, -f*D],
]
a3, a2, a1, a0 = [(-1)**r * sum(minor(J, A) for A in combinations(range(4), r))
                   for r in range(1, 5)]
R = a3*a2*a1-a1*a1-a3*a3*a0
assert R.c[0] < 0 and min(R.c[1:]) > 0
print("Routh-Hurwitz signs in ascending degree", ''.join('+' if x > 0 else '-' for x in R.c))

lo, hi = Q(0), Q(1)
assert R(lo) < 0 < R(hi)
for _ in range(128):
    mid = (lo + hi)/2
    if R(mid) < 0:
        lo = mid
    else:
        hi = mid
assert R(lo) < 0 <= R(hi)
assert Q('0.000819194611143281390411') < N(lo)/D(lo) < N(hi)/D(hi) < Q('0.000819194611143281390412')
print("Threshold in (0.000819194611143281390411, 0.000819194611143281390412)")
cut = 1/Q('0.87899')-1
assert Q('0.00081641545') < N(cut)/D(cut) < Q('0.00081641546')
assert N(cut)/D(cut) - Q('0.0008164') > Q('0.00000001545')
# N decreases with b. Bound N(B+.00035) by using a lower bound for B.
B_lower = 1/(1+hi)
y_edge = 1/(B_lower + Q('0.00035')) - 1
assert 0 < y_edge < cut
assert N(y_edge)/D(y_edge) < Q('0.0008164')
print("PASS equilibrium identities, strict monotonicity, unique threshold, overlap")

```

### File `decision.py`

```python
"""An exact threshold test. Uses rational arithmetic and the original Jacobian.

The polynomial below is given by ascending integer coefficients. Verify it by
a polynomial identity, without trusting the elimination that found it. The
irreducibility check is elementary polynomial arithmetic over F_11.
"""
from pathlib import Path
from fractions import Fraction as Q
import runpy, math, sys, io, contextlib

if not __debug__:
    raise RuntimeError('Enable assertions.')

a = [
    -99202762547817152634909787214078136001846270212080703245366725543558548334326382584506271469350646760734032461235675490443193551077805990577325469072461673565741901486310386950201447033209727889745,
    62106993486324258216691520264825323300701623152098067424353708019085984509092233437726486356292120697738414841822408217196848105802354743025337069903791863426448235755812880770457978389704095629393424,
    70386776431014361981140864667455696542546948180911696589175855817087230504794571757642248029280593027602512659023290238125397422938219507613741234247700180981982275623802511383604228686273156579864000000,
    2008056978647807557381699620232081698792497389916907642206115449796761489375555157503951114520918758465434042096167438970578542920465276199742755903034696572005509505563812548345087244350000000000000000000,
    -31123739655967755099561521845958201173529674065338638344178158844838322702632208299073038960567932685126111340854061380879811886697585648700076313563516260125838837202858260000000000000000000000000000000000,
    2317420996043251829515187995013997783586200407679843664431522701675487605811759120885091373905829350275296148345088743051236906267783217242522766054687170252500000000000000000000000000000000000000000000000,
    -50880094817880182148048646144834770164873425954844285667563841227086931263688399688738211926706630680405449340439533167329356565903643912500000000000000000000000000000000000000000000000000000000000000000,
    384607432142524135717248592392371959461830910611043596806394120774195925587162383272410472824322775669656436585543820000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
    -672105642745792352723769773243942816944438320986167092998189573726555084921647052499419473538760000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
]
with contextlib.redirect_stdout(io.StringIO()):
    data = runpy.run_path(str(Path(__file__).with_name('threshold.py')))

def remainder(x,y,p=0):
    x=list(x)
    while x and x[-1]==0:
        x.pop()
    while len(x)>=len(y):
        coef= (x[-1]*pow(y[-1],-1,p))%p if p else Q(x[-1],y[-1])
        for i,z in enumerate(y):
            x[len(x)-len(y)+i]-=coef*z
            if p: x[len(x)-len(y)+i]%=p
        while x and x[-1]==0:
            x.pop()
    return x

def divide(x,y):
    # Long division with leading coefficient last.
    x=list(x)
    out=[Q(0)]*(len(x)-len(y)+1)
    for k in reversed(range(len(out))):
        out[k]=x[k+len(y)-1]/y[-1]
        for j,c in enumerate(y):
            x[j+k]-=out[k]*c
    assert not any(x)
    return out

def poly_power(p,n):
    t=data['Poly'](1)
    for _ in range(n):
        t=t*p
    return t

def eval_a(x):
    return sum(c*x**i for i,c in enumerate(a))

def mobius():
    # N=z/(1+50z) maps z>=0 monotonically to 0<=N<1/50.
    b=[sum(a[j]*math.comb(8-j,i-j)*50**(i-j) for j in range(i+1)) for i in range(9)]
    assert b[0]<0 and min(b[1:])>0
    return b

def identity():
    d,n,r=(data[s] for s in ('D','N','R'))
    # Here D is the common positive denominator, N its parameter numerator.
    # Work with scaled integers so the equality can also be checked in Lean.
    scale=math.lcm(*(t.denominator for t in d.c+n.c))
    den,num=d*scale,n*scale
    h=sum(a[k]*poly_power(num,k)*poly_power(den,8-k) for k in range(9))
    residual=h*den*den
    quotient=data['Poly'](*divide(residual.c,r.c))
    assert residual.c==(quotient*r).c and len(quotient.c)==9
    return den,num,quotient,scale

def irreducible():
    # For degree eight it suffices to rule out factors of degrees 1,2,4
    # and check division of X^(11^8)-X. Record each Frobenius image.
    p=11
    f=[t%p for t in a]
    assert f[-1] and math.gcd(*a)==1
    y=[0,1]
    trace=[]
    for j in range(1,9):
        x=[0]*(p*(len(y)-1)+1)
        x[::p]=y
        y=remainder(x,f,p)
        trace.append(y+[0]*(8-len(y)))
        if j==4:
            z=trace[-1].copy()
            z[1]=(z[1]-1)%p
            a1,a2=f,remainder(z,f,p)
            while a2:
                a1,a2=a2,remainder(a1,a2,p)
            assert len(a1)==1 and a1[0]!=0
    assert y==[0,1]
    return trace

intervals=[('-0.025','-0.024'),('-0.002','-0.001'),
           ('0.000819194611143281390411','0.000819194611143281390412'),
           ('0.09038','0.09039'),('23','24'),('56','57'),('86','87'),('406','407')]
def roots():
    end=None
    for l,h in intervals:
        lo,hi=Q(l),Q(h)
        assert lo<hi and (end is None or end<lo)
        assert eval_a(lo)*eval_a(hi)<0
        end=hi
    assert len(intervals)==len(a)-1

def certify():
    identity()
    mobius()
    irreducible()
    roots()

def decimal(n):
    assert 1<=n<=1000
    low, high=0,10**n
    while low+1<high:
        k=(low+high)//2
        if k*50>=10**n or eval_a(Q(k,10**n))>0:
            high=k
        else:
            low=k
    assert eval_a(Q(low,10**n))<0
    assert high*50>=10**n or eval_a(Q(high,10**n))>0
    return ('0.'+str(low).zfill(n),'0.'+str(high).zfill(n))

def compare(x):
    if not 0<x<data['f']:
        raise ValueError('The comparison covers 0 < N < 7.41935.')
    if x>=Q(1,50):
        return 1
    v=eval_a(x)
    assert v
    return 1 if v>0 else -1

if __name__=='__main__':
    certify()
    print('PASS exact elimination, primitive degree 8 and irreducibility modulo 11.')
    print('PASS 8 distinct real roots, including a second positive root in (0.09038,0.09039).')
    l,h=decimal(60)
    print(l,'< N0 <',h)
    for arg in sys.argv[1:]:
        x=Q(arg)
        if compare(x)>0:
            print(arg,'> N0. Equilibrium attraction, Lean theorem.')
        elif x>=Q('0.0008164'):
            print(arg,'< N0. Cycle attraction outside the stable set, Lean theorem.')
        else:
            print(arg,'< N0. Oscillations outside the stable set, Lean theorem. Global cycle attraction needs external verification.')
```
