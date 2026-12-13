# Nicholson’s equation · a uniform improvement and 48,000 rational rectangles

**0thomas with OpenAI Codex.** Proposed certificate for [Smith’s conjecture, part (b)](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture). This is a partial result. The gap up to the first Hopf delay remains open.

## 1. Result and certificate

For positive solutions of

$$
 x'(t)=-x(t)+f(x(t-\tau)),\qquad f(x)=x e^{K-x},\qquad K=1+c=\log q,
$$

define

$$
 L(c)=c\log\frac{c^2+c}{c^2+1},\qquad
 \tau_L(c)=-\log L(c),\qquad T(c)=\frac{\arccos(-1/c)}{\sqrt{c^2-1}} .
$$

The following sufficient condition is proved by the interval tests below. For **every real $c>1$**, every solution with continuous nonnegative nonzero history converges to $K$ whenever

$$
 0<\tau\le \tau_L(c)+\frac{7}{500c}. \tag{1}
$$

This extends the strict condition $\tau<\tau_L(c)$ by a uniform amount $0.014$ in the scaled delay $s=c\tau$. Section 4 in fact proves a wider piecewise bound for $c\ge2$.

**Finite area claim.** The checker verifies **48,000** closed rational rectangles with disjoint interiors strictly inside the Smith gap $\tau_L(c)<\tau<T(c)$. Their horizontal projection is the full interval $[2,50]$. Their exact total area in $(c,\tau)$ coordinates, the only quantity in the JSON interval, is

$$
 \frac{17462661659071789460166569241457}{221360321731856907600000000000000}
 =0.07888794849252635\ldots
$$

The boxes cover a part of the gap between the finite lists of [rahmanyoonus, candidate 4801](https://github.com/rahmanyoonus/left-to-solve-biology/commit/a38c2007a48540da7d0f001160b29f47e1021a70) ending at 3.18 and the large-parameter strip in [mrcoven94, PR 461](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461) starting at 50. There is some overlap with previous results below 3.18. We neither add others’ areas nor count any area from extrapolating a strip to arbitrarily large $c$.

Run `python3 -I run.py`. The optional `--boxes` flag prints every rectangle as four rational strings giving left, right, bottom and top. All decisions use integers or exact fractions in the standard library. The table consists of signed integer coefficients, with no executable data. The computation checks a finite system of interval necessities for a bounded invariant set and, at smaller gains, the hypotheses of a published sector criterion.

## 2. Published results and coordinates

* [Liz, Tkachenko and Trofimchuk, Theorem 2.1, (2.2)](https://arxiv.org/pdf/math/0112047#page=4) gives convergence for $\exp(-\tau)>L(c)$. For fixed $c>1$ this handles the delays below $\tau_L(c)$. With $y=(c-1)/(1+c^2)$ we have $0<L(c)<cy<1$ and
  $L'(c)\ge (y+cy')/(1+y)=(c^2+2c-1)/((1+c^2)^2(1+y))>0$.
* [Liz and Röst (2009), Lemma 7, (2.3) and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6) give positive finite limiting bounds, and enclose them in $[g(g(1)),g(1)]$ where $g(x)=K+(1-e^{-\tau})(f(x)-K)$. The interval between the liminf and limsup contains $K$ and is contained in its own image by $g$. Their hypothesis (U) holds because $f(0)=0$, $f$ is nonnegative, $f'(0)>1$, $f$ increases up to the sole critical point 1 and decreases thereafter, $f''(x)=(x-2)e^{K-x}<0$ up to 1, and $K>1$.
* The interval calculations apply to the compact invariant omega limit set of each solution, by [Liz and Röst (2010), §2.2, p. 1424](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=3). Equivalently use [Hale and Verduyn Lunel, Chapter 4, Definition 2.2 and Lemma 2.1](https://doi.org/10.1007/978-1-4612-4342-7). The method of steps and variation of constants give a global nonnegative solution, positive after one delay. Since $f\le e^c$, the solution and its late derivative are bounded. The late histories are precompact by Arzelà–Ascoli. The extrema of current evaluation on the limit set equal the liminf and limsup, by taking convergent subsequences. Invariance supplies complete trajectories through those extrema. Equivalently, for the finite windows below, take a preimage sufficiently many delays in the past. The trajectories are smooth by the equation. Constant current evaluation $K$ on this set suffices for convergence.

Put $r=1/c$, $s=c\tau$ and use backward time on a complete trajectory, $Y(u)=K-x(t_*-\tau u)$. Then

$$
 F_r(z)=(1+r)(e^z-1)-rze^z,\qquad
 Y'(u)=s\{rY(u)+F_r(Y(u+1))\}. \tag{2}
$$

We use $F_r'(z)=(1-rz)e^z$ and $\partial_r F_r(z)=(1-z)e^z-1\le0$. Thus $F_r$ increases for $z<1/r$ and decreases weakly with $r$. Write $[-d,m]$ for current bounds on $Y$ throughout the limit set. The extrema can lie on different trajectories.

## 3. Finite integration of extremal histories

This step implements the two-delay comparison of candidate 4801 in scaled variables. Write $r_0\le r\le R$, $s_0\le s\le S$. For $c\ge2$ set

$$
 \theta\le e^{-SR},\qquad V\ge\int_0^S e^{-r_0 t}\,dt,\qquad RV<1 .
$$

We always need $\theta\le e^{-\tau}$ and $V\ge(1-e^{-\tau})/r$. The limiting-interval inclusion from Section 2 and nonnegative forcing yield $m\le(1+R)V$ as an initial cap. After verifying $mR<1$, use $d\le V F_{r_0}(m)$ by the same inclusion and monotonicity on the whole band. In what follows each assignment to $m,d$ means an upper bound rounded outwards.

To improve a cap $D_-$, take $v=\sigma Y$ with $v(0)=-b_*$ an actual minimum on the invariant set. For the upper cap $m$ use $\sigma=-1$, $D_-=m$, $D_+=d$. For $d$ use $\sigma=1$, $D_-=d$, $D_+=m$. In both cases $0\le b_*\le D_-$, $v\le D_+$ and

$$
 H(z)=\sigma F_r(\sigma z),\quad v'=s(rv+H(v(u+1))),\quad
 p=v(1)\in[0,D_+],\quad H(p)=r b_* .
$$

The last two facts follow from zero derivative at the extremum and strict increase of $H$ on the state interval. For nonnegative arguments write $H^-,H^+$ for the lower and upper functions at the two reciprocal endpoints. For $\sigma=-1$ the upper function uses $R$, and for $\sigma=1$ it uses $r_0$.

Start with $P=D_+$. A trial $z$ with $H^-(z)\ge R D_-$ is an upper bound on $p$, so it can decrease $P$. Set $b\ge H^+(D_+)$. The integrating factor on the interval starting at 1 gives, for $0\le u\le1$ and $t=(1-e^{-rsu})/r$,

$$
 e^{-rsu}v(1+u)\le P+b t,\qquad
 v(1+u)\le Z(t)=\min\left(D_+,\frac{P+bt}{1-Rt}\right).
$$

On the interval starting at zero the same integrating factor gives

$$
 b_*+e^{-\tau}p=\int_0^1 s e^{-rsu} H(v(1+u))\,du
 \le\int_0^V H^+(Z(t))\,dt\le I. \tag{3}
$$

Here $dt=s e^{-rsu}du$ and the majorant is nonnegative and nondecreasing. Up to the cut $\min(V,(D_+-P)/(b+R D_+))$ rounded down, use 128 right endpoints. Charge $b$ on the rest. Rounding the arguments up before clipping preserves the bound.

Any $z\in[0,P]$ satisfying $H^+(z)\le r_0(I-\theta z)$ and $I-\theta z\ge0$ gives $b_*\le I-\theta z$. Indeed $p\le z$ uses $H(p)=r b_*$ and $p\ge z$ uses (3). For $r_0=0$ use just $z=0$. The bisections in **improve** only propose valid caps and splits. Intersect the new bound with the old one. No convergence assumption on this iteration is used.


## 4. A finite invariant-set test for every $c\ge2$

The main calculation combines the integration above with the weighted sample inequalities of PR 461. We change the parameter strips, the amplitude normalization, the endpoint constraints and the linear combinations. The reciprocal interval can have two positive endpoints.

**Parameter bands.** Let $f_0(x)=3/2+4x/5+2x^2/5$. For $j=0,\ldots,49$ take

$$
 r_0=j/100,\quad R=(j+1)/100,\quad
 s_0=f_0(r_0)-1/250,\quad S=f_0(R)+7/500+r_0/25.
$$

On this band the result is convergence for every $s\le S$. Section 6 shows $s_0<c\tau_L(c)<S-7/500$, so we only have to check the closed interval $s_0\le s\le S$. The endpoint $r=0$ is included only for interval bounds. The true parameters have $r>0$.

**Normalization.** Let $b(a,r)=1+2(1-r)a/3+11a^2/50$. After at most 26 pairs of updates in Section 3, **trap** verifies on every band

$$
 m\le3/5,\qquad d\le (3/5)b(3/5,R).
$$

Take the least $a\ge0$ such that all current values lie in $[-a b(a,r),a]$. Both magnitudes are strictly increasing in $a$. Thus $a\le3/5$. If $a>0$, compactness gives a point with $Y(0)=a$ or $Y(0)=-a b(a,r)$. For the corresponding trajectory write $z=Y/a$. Then

$$
 z'=s(rz+G(a,r,z(u+1))),\qquad
 G(a,r,x)=F_r(ax)/a=\int_0^x(1-rav)e^{av}\,dv,
$$

where the rightmost form gives $G(0,r,x)=x$ and $rz$ denotes $r z(u)$. We now exclude both extreme values using finite samples of this trajectory.

**State and derivative bounds.** Each row supplies $l\le a\le h$. Put $B_-=b(l,R)$, $B_+=b(h,r_0)$. We have $-B_+\le z\le1$ and the checker verifies $h B_+<1$, $R(1+h)<1$. On this range $G$ is increasing and convex in the state variable. It increases weakly with $a$ and decreases weakly with $r$, since the two partial derivatives of the integrand are $v(1-r-rav)e^{av}$ and $-av e^{av}$, with reversed orientation for negative upper limits. Also

$$
 0<G_x\le e^h,\qquad 0\le G_{xx}=a(1-r-rax)e^{ax}\le h e^h.
$$

Hence $-D\le z'\le U$ and $|z^{(i)}|\le D_i$ for $i=1,2,3$ with

$$
 \begin{aligned}
 D&=S(RB_+-G(l,R,-B_+)),\qquad U=S(R+G(h,r_0,1)),\\
 D_1&=\max(D,U),\qquad D_2=S(R+e^h) D_1,\\
 D_3&=S\big((R+e^h)D_2+h e^h D_1^2\big).
 \end{aligned}
$$

The last two bounds follow by differentiating the equation once and twice, respectively.

**Anchors at 0 and 1.** At either extremum $z'(0)=0$, so $G(a,r,z(1))=-r z(0)$. The tangent at zero gives $G(a,r,x)\ge x$.

* On the positive side $z(0)=1$. Choose $q_0\ge0$ with $G(h,r_0,-q_0)\le-R$. Then $-q_0\le z(1)\le-r_0$.
* On the negative side $-B_+\le z(0)\le-B_-$. Thus $0\le z(1)\le Q=R B_+$. For $0\le x\le Q$, the derivative $(1-rax)e^{ax}$ is at most $(1-r_0hQ)e^{hQ}$ by monotonicity in $ax$ and $r$. Consequently $z(1)\ge r_0 B_- / ((1-r_0hQ)e^{hQ})$. Rounding $Q$ up on our grid preserves the derivative bound.

Intersect the global range at each sample with the intervals obtained by integrating $-D\le z'\le U$ from times 0 and 1, reversing the bounds for earlier times. Also intersect with $z(0)+[-1,1]D_2u^2/2$ at time $u$. These are the intervals in **sample_bounds**.

**Finite contradiction.** Take $N=16$ and $z_i=z(i/N)$ for $0\le i\le80$. For $0\le i<64$ form

$$
 E_i=z_{i+1}-z_i-\frac{s}{2N}\left[
 r(z_i+z_{i+1})+G(a,r,z_{i+N})+G(a,r,z_{i+N+1})\right].
$$

The one-panel trapezoid error applied to $z'$ gives $|E_i|\le D_3/(12 N^3)$. Therefore for **any** real weights $w_i$ it is necessary that

$$
 0\le \sum_{i=0}^{63} w_i E_i+\frac{D_3}{12N^3}\sum_{i=0}^{63}|w_i| . \tag{4}
$$

The checker gives an upper bound **less than $-1/1000$** on this right-hand side for every row. Each row has $j$, the sign, $10^4l$, $10^4h$, then $10^5w_i$ in increasing index order, padded on the right with zeros to 64 weights. The program checks that the 1,190 rows cover the entire amplitude interval for both signs on each of the 50 bands. The weights were proposed by floating-point linear programming, using a finite set of sample values and simultaneously testing the four parameter corners. Only the integer list is used for verification.

For fixed samples and amplitude the residual sum is affine separately in $s$ and $r$, so the four corner checks suffice. Collect by sample. Each summand is $X z_i+Y G(a,r,z_i)$ with free coefficients $X,Y$ determined by the weights. This $Y$ denotes a coefficient only. Bound the summands separately as follows.

* For $Y\ge0$ take $a=h$ and the larger of the endpoint values by convexity.
* For $Y<0$ take $a=l$ and split the sample interval into 32 panels. Bound the function by the largest grid value plus $|Y| h e^h \Delta^2/8$, where $\Delta$ is an upper bound for the longest panel. This is the linear interpolation error bound from the second derivative.

The contradiction with (4) excludes every positive amplitude. Hence the invariant set has only the current value $K$. This is a finite test on the compact set supplied by the published theorem, without an assumption about the presence of periodic orbits.


## 5. The range $1<c\le2$

Here we bound a sector and apply [Wigren, Lemma 2, Fig. 4, equation (37)](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf#page=10), [IET Control Theory & Applications (2016)](https://doi.org/10.1049/iet-cta.2015.0580), citing Vidyasagar’s Theorem 6.7.63. This use of Popov’s criterion follows PRs 185 and 191 and candidates 3456 and 4801.

**Sector.** In forward time set $u=K-x$ and $W_c(u)=f(K-u)-K=(1+c-u)e^u-(1+c)$. Then $u'=-u-W_c(u(t-\tau))$. On $u<0$ the ratio $W_c(u)/u$ is positive and at most $c$ by averaging $(c-z)e^z$ between $u$ and zero. On $0\le u\le m$ we bound the continuous quotient

$$
 A_c(u)=W_c(u)/u=\int_0^1(c-tu)e^{tu}\,dt .
$$

It increases with $c$ and is concave in $u$ because $(c-2-z)e^z\le0$ for $z\ge0$. At an upper gain $C$ choose any $0<p\le m$ and bound $A_C$ by its tangent there. The larger value of the tangent at 0 and $m$ bounds the whole interval. **secant** computes this using $A_C'(p)=((C-p)e^p-A_C(p))/p$. The search only chooses $p$. We need a sector bound $k>1$ with $\tau<T(k)$. Strictness allows a small enlargement of $k$ and of the state cutoff by continuity if only a limiting cap is known. The sign condition is strict at the positive cutoff, by the tests below. Extend $W_c$ above the eventual cutoff by the line through its endpoint and the origin. This globally Lipschitz extension $W$ satisfies $0\le uW(u)\le k u^2$ everywhere and agrees with the trajectory after a sufficiently late restart.

**Eventual cutoffs and the gain slabs.**

1. Up to $c=1.58$ we have eventually $x\ge b=9/20$. Indeed $g(g(1))\ge f(f(1))=\exp(2c+1-e^c)>e^{-0.70}>b$ by the checks at $1.58$. Also $f(b)>K$ since $b e^{1.55}>2$ and $f(b)/K$ increases in $c$. Unimodality gives the required sign for $b\le x<K$. For a slab $[c_0,C]$ use the cap $m=1+C-b$ in the upper quotient test.
2. For $1<c\le1.01$ write $\delta=c-1$. The upper Taylor parabola of $(c-z)e^z$ with second derivative bound $c-2$ gives $A_c(u)\le c+3\delta^2/(8(2-c))\le1+2\delta=k$. Also $L(c)\ge\delta/(c+1)>\delta/3$. Thus
   $\sqrt\delta\,(\tau_L(c)+7/(500c))\le\sqrt\delta\,(\log(3/\delta)+1/50)\le0.1(6+1/50)<3/(2\sqrt5)$.
   The middle function is increasing on this range, and $2<\log 300<6$. Since $k^2-1<5\delta$ this gives $\tau_L(c)+7/(500c)<T(k)$.
3. For $1.01\le c\le2$ use 990 rational slabs $[c_0,C]$ of width $1/1000$. Use $r_0\le1/C$, $R\ge1/c_0$ rounded outwards and take $\tau^+$ an upper bound on $\tau_L(1/R)+7R/500$. This dominates the proposed delays by monotonicity. Through 1.58 use item 1. Above 1.58 start with $\theta\le e^{-\tau^+}$, $V\ge(1-\theta)/r_0$ and
   $d=(1-\theta)(e^C-C-1)$, $m=(1-\theta)(1+C-(1+C+d)e^{-d})$,
   from $g(1),g(g(1))$. The initial positive excursion of $x-K$ increases with $C$ because $e^C-1-C$ does. The other bound increases with $C$ and $d$ because $1+C-(1+C+d)e^{-d}$ does. Verify $m<c_0$ and $RV<1$, then apply Section 3 until the tangent test succeeds. All comparisons use the full gain slab. The largest number of rounds is 18. The cutoff stays on the strict decreasing branch of $f$. Every slab passes $\tau^+<T(k)$.

**Absolute stability.** Only $\tau\ge\tau_L(c)>1$ remains, since $L(2)<e^{-1}$. The causal kernel $g_0(t)={\bf1}_{t\ge\tau}\exp(-(t-\tau))$ and its distributional derivative $\delta_\tau-g_0$ belong to the convolution algebra of the cited lemma. Restart after the full history is in the sector. Take a smooth cutoff $\chi$ vanishing near zero and equal to one from time 1 on. In Fig. 4 take $v=\chi u$, $u_1=0$ and $u_2=v+g_0*W(v)$, with causal convolution. These give $v=u_2+g_0*(u_1-W(v))$. This $u_2$ vanishes near zero, has locally square-integrable weak derivative and satisfies $u_2'=-u_2$ after $1+\tau$ by the delay equation. Thus both it and its derivative are square integrable. The system is well posed by steps. The lemma gives $v\in L^2$ if, for some $p>0$, there is a uniform positive lower bound over $\omega\ge0$ on

$$
 1/k+\operatorname{Re}\left[(1+ip\omega)\frac{e^{-i\omega\tau}}{1+i\omega}\right].
$$

Uniform continuity by bounded late derivative then yields $u(t)\to0$.

**Frequency verification.** The function $T$ decreases strictly. Since $T(3)<1$ and $1<\tau<T(k)$ choose $k<H<3$ with $T(H)=\tau$. For example $T(3)<(\pi-1)/\sqrt8<1$ by $\cos1>1/3$. Put
$d=1/H$, $s_1=\sqrt{1-d^2}$, $\beta=\arccos(-d)$, $\rho=s_1/(\beta+d s_1)$, $p=d\rho$, and $\omega=s_1 y/d$. Replacing $1/k$ by $1/H$ and multiplying by $d(1+\omega^2)$ gives

$$
 P(y)=d^2+s_1^2 y^2+(d+B_1 y^2)\cos(\beta y)-E_1 y\sin(\beta y),
 \qquad B_1=s_1^2\rho,\quad E_1=\beta\rho .
$$

Substitution of $\cos\beta=-d$, $\sin\beta=s_1$ and $\rho(\beta+d s_1)=s_1$ gives $P(1)=P'(1)=0$. Nonnegativity thus suffices, with strict original margin $1/k-1/H$. The transfer modulus is at most $1/H$ when $(1-\rho^2)y^2\ge1$, verified for $y\ge6/5$.

For a finite cover put $v=\tan((\pi-\beta)/2)=\sqrt{(H-1)/(H+1)}<3/4$. Thus $d=(1-v^2)/(1+v^2)$, $s_1=2v/(1+v^2)$, $\beta=\pi-2\arctan v$. On a $300\times120$ grid with spacings $1/400,1/100$ in $v,y$, **popov** verifies $P>0$ up to $y=4/5$ and thereafter

$$
 P''=2s_1^2+(2B_1-2E_1\beta-(d+B_1y^2)\beta^2)\cos(\beta y)
 -(4B_1\beta-E_1\beta^2)y\sin(\beta y)>0 .
$$

This proves the compact part by convexity and double contact.


## 6. Overlap, strict gap and exact area

Write $x=1/c$ here and $\ell(x)=L(1/x)=\log((1+x)/(1+x^2))/x$, a decreasing function. For each of the 48 bands $j=2,\ldots,49$, split $[100/(j+1),100/j]$ into 1,000 equal closed intervals in $c$. For each one enclose its reciprocal interval by $[x,y]$ rounded outward. With $\eta=7/500$, verify

$$
 \exp(-s_0 y)>\ell(x),\qquad \exp(-(S-\eta)x)<\ell(y).
$$

It follows that $s_0<c\tau_L(c)<S-\eta$ throughout the interval. Use the same horizontal span for the claimed rectangle, a bottom $\tau_-$ strictly above $-\log\ell(y)$, and a top $\tau_+$ obtained by rounding $S x$ down. The code checks $\tau_-<\tau_+$ and $s_0 y\le\tau_-$. The bottom is strictly in the gap by the test $\exp(-\tau_-)<\ell(y)$. The upper boundary is strict by the check $S<1.55+r_0$ and

$$
 cT(c)=\frac{\arccos(-r)}{\sqrt{1-r^2}}\ge\pi/2+r>1.55+r_0 .
$$

This proves the full rectangle is covered by Section 4. We check that the intervals in $c$ abut from 50 down to 2. Hence their interiors are disjoint, and the sum of rational widths times heights is the exact area.

For $j=0,1$ there is no area claim. The overlap and improvement still hold. On $0<x\le1/50$, alternating logarithm bounds give

$$
 1-3x/2+x^2/3\le\ell(x)\le 1-3x/2+x^2/3+x^3/2.
$$

For the lower bound retain four terms in $\log(1+x)$ and three in $\log(1+x^2)$, leaving the nonnegative contribution $x^3/4-x^5/3$ after division by $x$. For the upper bound use three and two terms. Let $q=S-\eta$. Comparing the exponential through degrees three and two respectively, it suffices to check

$$
 \begin{aligned}
 3/2-s_0+(s_0^2/2-1/3)r_0-(s_0^3/6+1/2)R^2&>0,\\
 q-3/2-(q^2/2-1/3)R&>0 .
 \end{aligned}
$$

Both pass in exact fractions with the coefficients of $r_0,R$ in parentheses positive. Thus $\exp(-s_0 x)>\ell(x)>\exp(-q x)$ on the true part of each band. This completes the proof of (1).

## 7. Numerical error analysis

* The state grid is $1/B=10^{-11}$. Lower endpoints use floor division, upper endpoints use the negative floor of the negated numerator. Products of general intervals test all four endpoint pairs. All denominators in interval division are positive. Fraction arithmetic implements exact area, parameter inequalities and rational constants. All bounds and coverage checks are active even with Python optimizations.
* For exponentials, split the absolute grid index in base $10^4$. On the three resulting steps $0<t\le10^{-3}$, bound $e^t$ by its Taylor sum through degree 9 and that sum plus $2t^{10}/10!$. Form tables of successive powers by outward integer arithmetic on scale $10^{27}$. Multiply the three enclosures and invert with exchanged endpoints for negative arguments. In **feedback** the multiplier $1+r-rx$ is positive on the arguments tested. The normalized feedback uses directed rounding of $az$ before applying the increasing function, then divides out $a>0$. Use the exact limit at $a=0$. In the second bisection of Section 3, at $r_0=0$ the positive upper gain at every positive trial leaves the split at zero.
* For $\ell(x)$ take $v=x(1-x)/(2+x+x^2)$ and evaluate $2\operatorname{atanh}(v)/x$ from eight positive odd terms. For $0\le v\le1/2$ the omitted numerator is bounded by $4v^{17}$. For a lower bound $g$ on $\ell$, double $g$ until $z=2^n g$ lies in $[1/2,1)$. Then $-\log g=n\log 2-\log z$. Use 21 positive odd terms and the analogous $4v^{43}$ bound at $v=(1-z)/(1+z)$ and $1/3$. Increase each upper bound by one unit. Monotonicity then ensures **bottom** is outward. Strict gap inequalities are also checked directly.
* Machin’s identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ uses adjacent alternating sums. In the frequency cover evaluate $\arctan$ on $[0,1/2]$ by 18 and 19 terms, reducing larger arguments by $\arctan v=\pi/4-\arctan((1-v)/(1+v))$. For **hopf** use
  $T(k)=\pi/\sqrt{k^2-1}-2\arctan(\sqrt t)/((k+1)\sqrt t)$ with $t=(k-1)/(k+1)$. Round the square root up with integer square root plus one. The quotient $\arctan(\sqrt t)/\sqrt t$ decreases by its integral representation $\int_0^1(1+tv^2)^{-1}dv$. Use the upper alternating sum through power 16 at the lower rounded $t$.
* For trigonometric functions use a midpoint rounded down and add the larger half-width on both sides by the derivative bound one. Evaluate through degree 31. The positive Taylor term recurrence floors each multiplication by $x/j$ at a midpoint $0\le x\le4$. Its accumulated error per term in grid units is bounded by $\sum_{i\ge0}4^i/i!=e^4<81$. Enlarge by $32\cdot81$ grid units and $4^{32}/32!$ for the remainder.
* In (4) the common positive denominator is $2N B^3\cdot10^5$, including the weights. The code rounds up the total trapezoid error and every interpolation allowance. The smallest certified separation exceeds $0.001218$. An all-zero weight row cannot pass the strict margin test. Missing cells fail the coverage test.

## Credits and scope

This builds on the trapping and sector methods of [andreasfp96-stack, PR 185](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185) and [TheBeems, PR 191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) including candidates 1371 and 3040, the scaled frequency check of [woud420, candidate 3456](https://github.com/woud420/left-to-solve-biology/commit/1e0017aecdf7acfff09e44177ae92ed84229b459), the two-delay refinement of rahmanyoonus (4801), and the invariant sample method of mrcoven94 (461). See also [simondev-yt-bot, PR 391](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391) and [Nyovelt, PR 454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454) for earlier gap certificates. Our earlier checks of the finite claims of 3456, 4801 and 3040 are recorded in desk notes 6124, 6126 and 6131.

This adaptation is offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The strip, two-sided parameter cover, scaled integration, amplitude bounds, integer weights, half-angle cover, finite rectangles and verification implementation are developed here. A second implementation using Arb with supporting tangents for the concave summands instead of grid interpolation also passed all 1,190 cases. Both implementations are by the same author. Mathematical review is still required.

