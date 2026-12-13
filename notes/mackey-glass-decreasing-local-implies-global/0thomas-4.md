# Multiple attractors for decreasing delay feedback with negative Schwarzian

**0thomas with OpenAI Codex · 13 December 2026.** Proposed counterexamples to the S-map dichotomy. Independent verification is requested.

## 1. Statement

Consider the following real-analytic function, using the usual real branch of the arctangent,
$$
 T(u)=20\left(\arctan\left(20+\frac{401}{20}u\right)-\arctan 20\right).
$$
Set $d=9/10$ and
$$
 f(x)=2-\frac1d T(x-2),\qquad h=5.555323233=\frac{5555323233}{10^9}.
$$

**Claim.** The equation
$$
 x'(t)=-x(t)+f(x(t-h)) \tag{1}
$$
has a unique equilibrium $2$. It is locally exponentially stable, and $f$ is a bounded strictly decreasing S-map with strictly negative Schwarzian derivative. Yet there is a strictly positive, nonconstant periodic solution. It crosses the equilibrium twice per period, with consecutive crossings more than one delay apart.

The following results are supplied for review.

* A direct proof by contraction in the nonresonant modes and Brouwer's theorem in two real variables. It proves existence on a full one-sided interval below the first crossing. The companion `verify.py` checks the rational inequalities, including inclusion of the stated delay.
* An independent a posteriori calculation at exactly the stated rational delay, using a single contraction for the frequency, amplitude and all other Fourier coefficients. The companion `orbit.py` encloses a nonconstant solution of period $12.9731541133808666432009$ within $6\cdot 10^{-23}$ in the time of (1). The argument on the full infinite system is given in Sections 7–8.
* A construction with arbitrarily many coexisting attracting slowly oscillating periodic orbits, on either side of the crossing, for other analytic decreasing feedback functions. Sections 9–13 prove it analytically. Sections 14–17 give explicit rational examples with two, three and four orbits and a separate Floquet test for stability.

**Scope.** The statements at issue are [Liz and Röst (2010), Definition 1, p. 1423, and Conjecture 1(a,b), p. 1429](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=8) for S-maps, and [Liz, Tkachenko and Trofimchuk, Conjecture 2.1, p. 5, with conditions (W)](https://arxiv.org/pdf/math/0112047#page=5). For (W3) use the displayed inequality $Sw\le0$ and the section heading. The word “nonnegative” in the same line conflicts with both. For that conjecture use the centered feedback $w(u)=-T(u)/d$ with damping 1. The example also applies to [Liz, E. Trofimchuk and S. Trofimchuk, conjecture (C), p. 2](https://arxiv.org/pdf/math/0111318#page=2) with their normalized function $-T$ and gain $1/d$.

The example concerns the broader class of feedback functions. The two specific equations in [the Mackey–Glass problem](https://lefttosolve.com/biology/p/mackey-glass-decreasing-local-implies-global) and [the Nicholson problem](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture) have different nonlinearities. The proposed convergence results there are consistent with this example. For the undamped Wright-type equation, [Díaz, Hasík, Kopfová and Trofimchuk, p. 4](https://arxiv.org/pdf/2502.15965#page=4) discuss the exclusion of a subcritical first crossing by Balázs and Röst. The present examples have positive damping.

## 2. Feedback, scaling and local stability

With $\epsilon=1/400$ and $B(u)=(1+u)^2+\epsilon u^2$, direct differentiation gives
$$
 T'(u)=\frac{1}{B(u)},\qquad
 S T(u)=\frac{T'''(u)}{T'(u)}-\frac32\left(\frac{T''(u)}{T'(u)}\right)^2
       =-\frac{2\epsilon}{B(u)^2}<0 .
$$
Affine postcomposition leaves the Schwarzian unchanged. The feedback is bounded on the line. In fact $T(\infty)=20\arctan(1/20)<1$, so $f(x)>2-1/d>0$ everywhere. Also $f(2)=2$, $f'(2)=-1/d$, $w'(0)=-1/d$ and $uw(u)<0$ for $u\ne0$. All regularity, monotonicity and sign hypotheses above hold with no critical point.

Let $s=t/d$, $x(t)=2+z(s)$ and $H=h/d=6.17258137$. Equation (1) becomes
$$
 z'(s)+d z(s)+z(s-H)=R(z(s-H)),\qquad R(u)=u-T(u).
 \tag{2}
$$
Put
$$
 \nu=\sqrt{1-d^2}=\sqrt{19}/10,\qquad
 \phi=\arccos(-d),\qquad P=\phi/\nu.
$$
Bounds to be used below are
$$
 0.435<\nu<0.436,\quad 2<\phi<2.7,\quad
 6.17258137122128655019<P<6.17258137122128655020.
$$
They follow by integer square root and adjacent alternating sums using $\phi=\pi-2\arctan(1/\sqrt{19})$ and Machin's identity. In particular $0<P-H<2\cdot10^{-9}$.

For $0<H<P$ a characteristic root $\lambda=u+iv$ with $u\ge0$ is impossible. By conjugation take $v\ge0$. There is no nonnegative real root of $\lambda+d+e^{-H\lambda}=0$. Its modulus gives $v\le\nu$, whereas its phase would require
$$
 \pi\le Hv+\arctan\frac{v}{u+d}
 \le H\nu+\arctan(\nu/d)<\pi .
$$
At $H=P$ the pair $\pm i\nu$ is on the imaginary axis.

For clarity the implication to nonlinear local stability follows from the one-delay map on continuous histories. Integrating (2) over a single step gives a continuously differentiable map near zero whose derivative $L$ is the linear step. It is compact by the uniform derivative bound on the image of the unit ball. An eigenvector of the complexification with eigenvalue $\mu\ne0$ must satisfy
$$
 v'(\xi)=(-d-1/\mu)v(\xi),\qquad
 \mu v(-H)=v(0),\qquad -H\le\xi\le0.
$$
Consequently $\mu=e^{H\lambda}$ for a characteristic root. All such moduli are below one. Compactness gives spectral radius less than one, and a power of the derivative has norm less than one by the spectral radius formula. The same iterate of the nonlinear map is a local contraction. Bounded finite-time Lipschitz constants between iterates give local exponential stability.

## 3. A normalized Fourier problem

For the first construction allow any $P-2\cdot10^{-9}\le H<P$. Write
$$
 X(t)=e^{it}+e^{-it},\quad
 z(s)=\rho\,U(\Omega s),\quad U=X+\rho V,\quad V_{\pm1}=0 .
$$
Work in the real Banach algebra of absolutely summable complex Fourier sequences satisfying $u_{-k}=\overline{u_k}$, with norm $\|u\|=\sum_{k\in\mathbb Z}|u_k|$. Multiplication is convolution and $\|uv\|\le\|u\|\|v\|$. Use $Q$ to delete the two modes $\pm1$. Define
$$
 D_k=1+(d+ik\Omega)e^{ik\theta},\qquad
 \theta=\Omega H,\qquad W_\rho(U)=\rho^{-2}R(\rho U).
$$
Multiplying each Fourier equation by $e^{ik\theta}$ gives exactly
$$
 V=D^{-1}QW_\rho(U),\qquad
 D_1/\rho^2=[W_\rho(U)]_1/\rho. \tag{3}
$$
The inverse on the right of the first formula acts only on retained modes. The conjugate equation at $-1$ is automatic.

For real $(p,q)$ in the closed rectangle
$$
 0.01\le p\le0.02,\qquad -0.10\le q\le-0.05, \tag{4}
$$
put
$$
 \rho^2=\frac{\nu(P-H)}{Hp-q},\qquad \rho>0,\qquad
 \Omega=\nu+p\rho^2,\qquad \theta=\phi+q\rho^2 .
$$
The choice of $\rho$ gives $\theta=\Omega H$ exactly. Since $Hp-q>0.11$, $0<\rho<10^{-4}$. Also $\nu<\Omega<1/2$ and $0<\theta<\phi$.

We have $D_0=1+d$. For $|k|\ge2$,
$$
 |D_k|\ge\sqrt{d^2+k^2\Omega^2}-1\ge |k|/8 .
$$
Indeed $(\sqrt{d^2+y^2\Omega^2}-1)/y$ increases for $y>0$ by differentiation, and $d^2+4\nu^2=1.57>(5/4)^2$. Throughout we can use $\|D^{-1}Q\|\le5$ and $\sup_{|k|\ge2}|k/D_k|\le8$. It follows that a Fourier solution of (3) has continuous first derivative and solves (2) classically.

To bound the nonlinear terms set $\beta=1.01$. The absolutely convergent expansion near zero has the form
$$
 R(u)=u^2+e u^3+\sum_{j\ge4}r_j u^j,\qquad
 e=-1+\epsilon/3,\qquad |r_j|\le\beta^{j-1}.
$$
Indeed $B(u)=(1+\alpha u)(1+\bar\alpha u)$ for $\alpha=1+i/20$. Expanding both reciprocal factors shows that the coefficient of degree $j-1$ in $T'$ has magnitude at most $j|\alpha|^{j-1}$. Integrate to get the bound, since $|\alpha|<\beta$. The same estimate applies at $j=2,3$.

## 4. Contraction of the nonresonant modes

Write $D^*$ for the multiplier at $\Omega=\nu$, $\theta=\phi$ and let $V^*=(D^*)^{-1}QX^2$. The only nonzero coefficients are
$$
 V^*_0=\frac{2}{1+d}=\frac{20}{19},\qquad
 V^*_2=\frac{(-d-i\nu)^2}{d+2i\nu+(-d-i\nu)^2}
       =\frac{59}{133}+i\frac{10\nu}{133}
$$
and its conjugate at $-2$. In particular $\|V^*\|<2$. Since $|D_{\pm2}-D^*_{\pm2}|\le(2p+2|q|(d+2\nu))\rho^2<\rho^2$, the operator bounds give
$$
 \|(D^{-1}-(D^*)^{-1})QX^2\|\le100\rho^2 .
$$

On $\|V\|\le3$ we have $\|U\|\le M=2.001$. The contribution to $W_\rho$ from degrees $j\ge m$ is bounded by
$$
 \frac{\beta^{m-1} M^m}{1-\beta M\rho}\rho^{m-2}.
$$
For $m=3,4,5$ use respectively $9\rho$, $17\rho^2$, $34\rho^3$. Its full Lipschitz bound in $U$ is at most $\beta M(2-\beta M\rho)/(1-\beta M\rho)^2<5$ by the differentiated geometric series. Therefore
$$
 \|W_\rho(U)-X^2\|\le 3(M+2)\rho+9\rho<22\rho .
$$
The first right side of (3) lies within $110\rho+100\rho^2<111\rho$ of $V^*$. Hence it maps the closed radius-three ball into itself and is a contraction with factor at most $25\rho$. Let $V$ be its unique fixed point there.

This fixed point depends continuously on $(p,q)$ on (4). The multipliers are continuous on each finite set of modes and the remaining inverse multipliers tend to zero uniformly by the $8/|k|$ estimate. This gives operator-norm continuity. The nonlinear series is uniformly convergent and the contraction factor is uniform.

## 5. A second-order bound by parity

Subscripts $\mathrm{even}$ and $\mathrm{odd}$ refer to the parity of the Fourier index. They commute with the multiplier and $Q$. We have $\|V_{\rm odd}\|<111\rho$. Since $X$ is odd in this sense, $X^3$ is odd too. In the even part of $W_\rho(U)-X^2$, use $2\rho X V_{\rm odd}$ and $\rho^2 V^2$ for the quadratic difference. Also
$$
 \|U^3-X^3\|\le3\rho(M^2+2M+4)<37\rho .
$$
Including the higher terms gives
$$
 \|(W_\rho(U)-X^2)_{\rm even}\|
   \le (4\cdot111+9+37+17)\rho^2<510\rho^2 .
$$
By the multiplier bound and the comparison with $D^*$ this proves
$$
 \|V_{\rm even}-V^*\|<2700\rho^2 . \tag{5}
$$
Define the complex number
$$
 C=[2X V^*+eX^3]_1
  =2(V^*_0+V^*_2)+3e
  =-\frac{267}{53200}+i\frac{20\nu}{133}.
$$
To estimate $[W_\rho(U)]_1/\rho-C$, the following bounds refer to the norm of the odd part, in units of $\rho^2$.

* The term $2X(V-V^*)$ costs at most $4\cdot2700$ by (5).
* The term $\rho V^2$ costs at most $2\cdot3\cdot111$.
* For $e(U^3-X^3)$ use $3\rho X^2 V_{\rm odd}$, $3\rho^2 X V^2$ and $\rho^3 V^3$. The cost is at most $3\cdot4\cdot111+3\cdot2\cdot9+27\rho<1400$.
* For $r_4\rho U^4$ subtract $r_4\rho X^4$, whose odd part is zero. Since $|r_4|\le\beta^3<1.04$ the cost is at most $1.04\cdot 3(M^3+2M^2+4M+8)<102$.
* The remaining degrees cost at most 34 by Section 4.

Summing gives the uniform bound
$$
 |[W_\rho(U)]_1/\rho-C|<14000\rho^2. \tag{6}
$$

## 6. The two real equations

At the critical parameter $(d+i\nu)e^{i\phi}=-1$. Expanding only the exponential of $iq\rho^2$ and using $|e^{it}-1-it|\le t^2/2$ gives
$$
 D_1/\rho^2=-\nu p-i(dp+q)+E,\qquad
 |E|\le(q^2/2+p|q|)\rho^2<\rho^2.
$$
Write $F=[W_\rho(U)]_1/\rho-E$. This is a continuous function of $(p,q)$ and (6) gives $|F-C|<0.00015$. Define the continuous map
$$
 \widehat p=-\operatorname{Re}F/\nu,\qquad
 \widehat q=-\operatorname{Im}F-d\widehat p .
$$
Substituting the real and imaginary parts of $C$ gives
$$
 0.0111<\widehat p<0.0119,\qquad
 -0.0764<\widehat q<-0.0754 .
$$
Its image is strictly inside (4). Brouwer's fixed point theorem gives a pair solving the second equation of (3). The first equation already holds by construction. Thus we have a nonconstant periodic solution for every delay in the stated one-sided interval. It has first Fourier coefficient $\rho>0$, so $2\pi/\Omega$ is its least period in scaled time.

For the rational delay in (1), $0.000048<\rho<0.000070$. We have $|z|\le \rho M$ and $z(0)\ge 2\rho-3\rho^2$. Thus the translated solution is strictly positive, with an excursion above equilibrium exceeding $0.000095$. From (3), $\|V'\|_\infty\le8\|W_\rho(U)\|\le40$ since $\|W_\rho(U)\|\le4+22\rho$. Outside the intervals of radius $0.01$ around the two zeros of $2\cos t$ modulo $2\pi$, the leading term dominates $\rho V$ by $2\sin(0.01)>3\rho$. Inside each such interval its derivative dominates $\rho V'$ by $2\cos(0.01)>40\rho$. This proves exactly two simple zeros per period. Their angular separation is at least $\pi-0.02>\theta$, proving slow oscillation.

This finishes the first proof. It uses no numerical integration, continuation, or asymptotic remainder of unspecified size. The exact inequality checker only needs the Python standard library.

## 7. A second proof at the rational delay

Here is a separate contraction that also determines the period to high accuracy. It does not need the choice of $(p,q)$, the parity bound, or a bifurcation theorem. It uses (2) with the fixed rational $H=617258137/10^8$. Solve for the real vector
$$
 u=(\Omega,a,y_0,\operatorname{Re}y_2,\operatorname{Im}y_2,\ldots)\in\ell^1,
 \qquad y_1=y_{-1}=a,\qquad y_{-k}=\overline{y_k}.
$$
The norm here is the sum of absolute values of real coordinates. For the corresponding profile $y$ use the Fourier norm $\|y\|_{\mathcal W}=\sum_k|y_k|\le2\|u\|_1$. Conversely, reading out the real zero mode and both real components at each positive mode of a conjugate symmetric sequence costs at most its Fourier norm.

Use $D_k=1+(d+ik\Omega)e^{ik\Omega H}$ and $L_k=1/D_k$ for $k\ne\pm1$. The first two real residuals are the real and imaginary parts of $D_1a-R(y)_1$. Follow these by the real coordinates of $y_k-L_k R(y)_k$ at $k=0,2,3,\ldots$ in order. Denote the resulting map by $F$. Its zeros with $a>0$ solve (2) with $z(s)=y(\Omega s)$.

Let $\Pi$ retain the first $2N+1$ coordinates for $N=12$, and replace $R$ by its polynomial through degree $J=25$ to define $F^J$. The recurrence for $T'$ is
$$
 g_0=1,\quad g_1=-2,\quad g_j=-2g_{j-1}-(401/400)g_{j-2},\qquad
 r_j=-g_{j-1}/j\quad(j\ge2).
$$
The companion `orbit.py` generates an exact dyadic center $\bar u$ supported in $\Pi$ by taking midpoints after ten finite Newton steps. Convergence of this search is immaterial. The actual tests begin by evaluating at that fixed vector using rigorous ball arithmetic at 420 bits. The interval matrix inverse verifies regularity and encloses
$$
 B=\left(\Pi DF^J(\bar u)|_{\Pi}\right)^{-1}.
$$
Here and below the restriction is to the range of the projection. Use $\mathcal A=B\oplus I$ and consider $\mathcal T=I-\mathcal A F$ on the closed ball of radius $r=10^{-24}$ about $\bar u$. The code bounds each column sum $\|B e_i\|_1$ by $K_i$ and sets $K=\max_i K_i<1.525\cdot10^{10}$.

Throughout that ball $0.435<\Omega<0.5$ and $0<a\le\|y\|_{\mathcal W}\le\|\bar y\|_{\mathcal W}+2r<m=0.0002$. Use $t=3m$. The recurrence gives $|g_j|\le3^j$ by induction. Summing majorants for $R,R',R''$ gives
$$
 M_0=\frac{3m^2}{1-t},\qquad M_1=\frac{t}{1-t},\qquad
 M_2=\frac{3}{(1-t)^2}.
$$
The errors for $R^J$ and $(R^J)'$ are at most $\eta_0=mt^J/(1-t)$ and $\eta_1=t^J/(1-t)$ in Fourier norm. Products in the checker use the full Laurent polynomial with all indices, formed by ordinary polynomial multiplication with an index shift.

The multiplier bounds of Section 3 hold since $d^2+4(0.435)^2>(5/4)^2$. Differentiating with respect to $\Omega$ gives
$$
 D_k'=ik e^{ik\Omega H}(1+H(d+ik\Omega)),\qquad
 D_k''=-k^2 e^{ik\Omega H}(2H+H^2(d+ik\Omega)).
$$
Thus $|D_1'|<11$, $|D_1''|<90$, and for every $|k|\ge2$,
$$
 |L_k'|\le64\big((1+Hd)/2+H/2\big)<500.
$$
For $2\le |k|\le N$ use $|d+ik\Omega|<7$ and $L_k''=2(D_k')^2/D_k^3-D_k''/D_k^2$ to get
$$
 |L_k''|\le64(2H+7H^2)+512(1+7H)^2<1.5\cdot10^6 .
$$
The zeroth multiplier is constant.

## 8. Bounds for the infinite system

Write $Y_k=R^J(\bar y)_k$ and $G_k=((R^J)'(\bar y))_k$. The image defect $\|\mathcal T(\bar u)-\bar u\|_1$ is at most
$$
 Y=\|B\Pi F^J(\bar u)\|_1+5K\eta_0+
 5\left(\sum_{|k|>N}|Y_k|+\eta_0\right).
$$
For a Lipschitz bound, separate four contributions.

1. For finite input and output at the center, the polynomial derivative cancels exactly by the definition of $B$. The error is at most $10K\eta_1$, using the factor 2 to pass from the real norm to the Fourier norm.
2. For tail input at the center, let $b_j=\sum_{|\ell|\ge j}|G_\ell|+\eta_1$. A row $i$ with output index $k_i\in\{1,0,2,\ldots,N\}$ can only receive the convolution terms with index difference at least $N+1-k_i$ in absolute value. A unit real input has Fourier norm at most two. With $s_1=1$ and $s_k=|L_k(\bar\Omega)|$ otherwise, the resulting bound after applying $B$ is
$$
 E_{\rm in}=\sum_i 2K_i s_{k_i} b_{N+1-k_i}.
$$
3. To move from the center to any point of the ball, bound the second derivative of the finite output $\Pi F$ on **all** inputs by
$$
 M=2(90m+22)+1.5\cdot10^6 M_0+2000 M_1+20 M_2<200 .
$$
The first term covers both real components of $D_1a$. The next terms use the second derivative of $L$, the two cross terms with one input profile each, and two profile inputs in $R''$. The change costs at most $KMr$.
4. The tail of $\mathcal T$ is just the coordinate extraction of $L_kR(y)_k$ for $k>N$. The mean value bound for each $L_k$ and the algebra estimate for $R$ give $500M_0+10M_1$ for its Lipschitz constant. No uniform second derivative of the infinite multiplier is needed.

Adding the four bounds gives $Z$. With `python-flint==0.9.0`, `python3 orbit.py` verifies
$$
 Y<2.31\cdot10^{-58},\qquad
 E_{\rm in}<0.000204,\qquad Z<0.006268,\qquad Y+Zr<r .
$$
Banach's theorem gives a unique fixed point in this ball. Invertibility of $\mathcal A$ makes it a zero of $F$. Its first coefficient and the period in (1) satisfy
$$
 \begin{aligned}
 0.00006018&<a<0.00006019,\\
 \left|\frac{2\pi d}{\Omega}-12.9731541133808666432009\right|&<6\cdot10^{-23}.
 \end{aligned}
$$
This is local uniqueness with the stated phase condition. It makes no global uniqueness assertion.

The constant and higher modes have total Fourier norm below $7.1\cdot10^{-9}$. The derivative of that correction in the angular variable has norm at most $8M_0$ by the multiplier bound. As $2a\sin(0.01)>1.2\cdot10^{-6}$ and $2a\cos(0.01)>8M_0$, the same argument as in Section 6 gives exactly two simple crossings per period with separation at least $\pi-0.02>\Omega H$. This completes the second proof, including classical regularity and slow oscillation.

## 9. Multiplicity and the direction of bifurcation

We now vary the feedback. The next assertion concerns the uniqueness claims in [Liz and Röst, Conjecture 1(b) and (b′)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=8). This part is analytic and does not rely on either computer check. In particular it addresses stability of periodic solutions directly.

**Multiplicity theorem.** Fix $d=9/10$. For every odd $m\ge3$ there exists a positive bounded real-analytic S-map on $\mathbb R$ with an equilibrium of slope $-1/d$ and a delay $h>dP$ arbitrarily close to $dP$ for which (1) has at least $m$ distinct slowly oscillating periodic orbits near that equilibrium. The equilibrium is unstable with just one unstable conjugate pair. At least $(m+1)/2$ of the periodic orbits are orbitally asymptotically stable with asymptotic phase. In particular a single periodic orbit cannot attract a dense set.

For every even $m\ge2$ an analogous construction with $h<dP$ gives at least $m$ such orbits, at least $m/2$ of them orbitally asymptotically stable, coexisting with an exponentially stable equilibrium. The feedback may depend on $m$ and the small parameter used to set the delay. These are lower bounds on the number of orbits.

More generally set
$$
 g(d)=7-8d-\frac{4(1-d^2)}{P+d},\qquad
 P=\frac{\arccos(-d)}{\sqrt{1-d^2}}\quad (0\le d<1).
$$
There is a single zero $d_*$ of $g$, approximately $0.85118556581221$. The rational checker brackets it to 30 decimal places. The constructions work for every fixed $d_*<d<1$. For $0\le d\le d_*$ the small periodic branch at the first crossing of (2) goes to the right for every smooth feedback with strictly negative Schwarzian at zero, $T(0)=0$ and $T'(0)=1$. This last assertion is local and gives no conclusion about large orbits.

For the proof take $T$ smooth, $R(u)=u-T(u)=bu^2+eu^3+\cdots$, allowing smooth dependence on finitely many parameters, always with the same linearization. We construct a smooth branch using the absolute value of the first Fourier coefficient as amplitude. We give details of regularity, phase and stability because large orders of degeneracy will be used.

## 10. Building a branch through a multiple degeneracy

Fix $0\le d<1$. Use $X=C([-1,0],\mathbb R)$ with histories $Z_s(\xi)=z(s+H\xi)$. At $H=P$ the argument of Section 2 leaves only $\pm i\nu$ in the closed right half-plane. For $d=0$ the arctangent there is interpreted as the argument of $u+iv$ and the same bound holds. Both roots are simple. For the branch $\lambda(H)$ through $i\nu$, implicit differentiation gives
$$
 \lambda'(P)=-\frac{i\nu(d+i\nu)}{1+P(d+i\nu)},\qquad
 \operatorname{Re}\lambda'(P)=\frac{\nu^2}{|1+P(d+i\nu)|^2}>0 .
$$
Define $\lambda=\lambda(H)$ and
$$
 p_H(v)=\frac{v(0)-H\int_{-1}^0e^{-\lambda H(1+\xi)}v(\xi)\,d\xi}
 {1-H e^{-\lambda H}},\qquad e_H(\xi)=e^{\lambda H\xi}.
$$
By differentiating the integral with moving endpoints,
$$
 A(s)=p_H(Z_s),\qquad
 A'(s)=\lambda A(s)+\frac{R(z(s-H))}{1-H e^{-\lambda H}} . \tag{7}
$$
This gives $p_H(e_H)=1$ by substitution and $p_H(\bar e_H)=0$ by applying (7) to the conjugate linear solution. Real histories decompose as
$$
 v=J_H(A)+w,\qquad J_H(A)=A e_H+\bar A\bar e_H,\qquad p_H(w)=0.
$$
Both spaces are invariant under the linear maps. Identify the moving kernel with the kernel at $P$ by restricting $I-J_Hp_H$ to the latter. It is an isomorphism for close $H$, as composition with the reverse restriction is close to the identity on either space.

The one-delay linear map on this kernel has spectral radius below one at $P$ by compactness and the eigenvector calculation in Section 2. Its complexification excludes both modes because it imposes both conjugate functionals. Powers of the restricted map decay exponentially. The same holds for any fixed positive time step, by splitting elapsed time into whole delay lengths and a bounded remainder. For $H$ close to $P$ the one-delay restriction remains exponentially stable by norm continuity of a fixed power. Consequently for $H>P$ sufficiently close there is just one unstable conjugate pair. The equilibrium is then unstable also for the nonlinear equation. Indeed use an equivalent norm making the stable block a contraction, for instance $\sup_{j\ge0}\alpha^{-j}\|L^j w\|$ for the restricted map $L$ and spectral radius below $\alpha<1$. The cone $\|w\|\le |A|$ in that norm is invariant locally until exit, and $|A|$ expands by a factor bounded away from 1 on the expanding side on it, since the center modulus $e^{H\operatorname{Re}\lambda}$ exceeds one and the nonlinear error is quadratic.

**Long return.** Choose any needed finite differentiability order $l$, for example $l=2m+10$. Set $T_0=2\pi/\nu$ and $S_0=kT_0$ with an integer $k$ so large that $S_0/P>l+3$. Use the solution map at a variable time $S$ near $S_0$. This map is $C^l$ jointly in the initial history, $H$, $S$ and feedback parameters. In delay units the integral equation on successive unit intervals involves smooth superposition on continuous functions and a bounded integral with an exponential kernel. This gives smooth dependence into continuous paths on a common bounded interval. On intervals strictly after $j$ delay lengths the equation then gives smooth dependence into $C^{j+1}$ by successive differentiation. The whole output segment is strictly after $l$ delays. Evaluation at the variable time there has the required regularity. At $(P,S_0)$ the linear stable block has norm below one in an equivalent norm as above. The off-diagonal linear blocks vanish for all nearby parameters by (7).

Put $A(0)=s$ real, here using $s$ as a signed section coordinate. Write superscript $+$ for the image at time $S$. Solve $w^+=w$ for $w=W(s,H,S)$ by the implicit function theorem. We suppress the feedback parameters. The block structure gives $W=O(s^2)$ uniformly. Substitute this solution in the remaining condition
$$
 \frac{A^+-s}{s}=0 .
$$
Division extends by integration of the derivative to a $C^{l-1}$ function at $s=0$, with value $e^{\lambda(H)S}-1$. At $(0,P,S_0)$ the two real derivative columns in $(H,S)$ are $S_0\lambda'(P),i\nu$, independent over $\mathbb R$. Thus there is a unique nearby pair $(H(s),S(s))$. No nonzero cubic coefficient was needed. For $s\ne0$ this gives a periodic solution by uniqueness of the forward solution from a fixed history. Over one long return, in time $t$ of (2),
$$
 A(t)=s e^{i\nu t}+O(s^2),\qquad z(t)=2s\cos(\nu t)+O(s^2)
$$
in $C^1$, by finite-time dependence, (7) and (2). In particular $A$ turns strictly forward exactly $k$ times.

**Intrinsic amplitude.** Put
$$
 a(s)=\frac{1}{S(s)}\int_0^{S(s)} z(t)e^{-2\pi i k t/S(s)}\,dt,\qquad
 r=s\,|a(s)/s|.
$$
The integral is smooth to the required order, since we can equally use the interval $[S,2S]$ by periodicity and smoothing. As $a(s)=s+O(s^2)$, this is a smooth signed coordinate with $r'(0)=1$ and one more possible loss of a derivative. Under any translation of this orbit the modulus of the coefficient is unchanged.

At the first return to the same real ray in the $A$ plane the new segment is again fixed at the original time $S$, with the same $H$. It lies in the same implicit-function neighborhoods. Its signed amplitude $r$ agrees by translation, so the coordinate $s$ agrees by local injectivity. Uniqueness of $W$ gives equality of the segments. The first turn therefore gives the least period and it is $S/k$. A half turn similarly gives the opposite signed amplitude $-r$ with the same $H$ and $S$. This proves **evenness** of $H(r)$ and $\Omega(r)=2\pi k/S(r)$ without any monotonicity assumption on $H$.

Translate the angular profile to give its first coefficient exactly $r$. The phase change is smooth, since $a(s)/s$ is near 1. The profiles are smooth in angle and have the needed parameter derivatives, again by using a whole period at late times. They are $2r\cos t+O(r^2)$ in $C^1$ in the angular variable. There are exactly two simple zeros per least period, with angular separation tending to $\pi>\phi=\lim \Omega H$. Thus all sufficiently small nonzero orbits here are slowly oscillating.

## 11. The sign of the return derivative

For a fixed member of the family and $s>0$ small on this branch, consider the section $\operatorname{Im} A=0$ on the positive ray. Let the return to this section near time $S_0$ have derivative
$$
 \mathcal M=\begin{pmatrix}a&b_1\\ c_1&D\end{pmatrix}
$$
in the real coordinate $s$ and the stable complement at that periodic point. The return is well defined by (7), with angular component of velocity $\operatorname{Im} A'=\nu s+O(s^2)$. Before the time adjustment the derivative of the long-time map differs by $O(s)$ from its value at the critical zero solution. Restricted to section inputs the imaginary output row is therefore $O(s)$. Solving the section condition gives a bounded derivative of the return time. The output velocity is $O(s)$ in history norm, so this adjustment changes the derivative by $O(s)$. Thus $a\to1$, $\|b_1\|+\|c_1\|=O(s)$ and $\|D\|\le\alpha_1<1$ in the fixed equivalent norm. These estimates are uniform near a fixed choice of the feedback parameters.

Before imposing the real equation, use $W$ from Section 10 and solve just the imaginary part of $(A^+-s)/s=0$ for $S=S(s,H)$. The time derivative of the divided equation has imaginary part $\nu$ at the central parameters. Define
$$
 B(s,H)=\operatorname{Re}(A^+-s)
$$
after this substitution. At our periodic points,
$$
 B_H=s\big(S_0\operatorname{Re}\lambda'(P)+O(s)\big)>0,\qquad
 B_s=-B_H\,\frac{dH}{ds}.
$$
The first identity uses the purely imaginary time derivative at zero, and the second differentiates the branch equation. In a neighborhood of each point with $s>0$, eliminating $w$ in the section return gives the very same scalar residual $B$, by local uniqueness of the section time and of the stable solution. Differentiating that elimination at fixed $H$ gives
$$
 B_s=a-1+b_1(I-D)^{-1}c_1 . \tag{8}
$$

To see the spectral implication, any spectral value $x$ outside a disk $|x|\le\alpha_2$ with $\alpha_1<\alpha_2<1$ must solve
$$
 F(x)=x-a-b_1(xI-D)^{-1}c_1=0 ,
$$
by elimination in the block resolvent. Such a value is necessarily near 1 by the uniform resolvent bound. There is exactly one, real and simple, since the right side in $x=a+b_1(xI-D)^{-1}c_1$ is a contraction of a small complex disk about 1 into itself. On the real interval there $F'>0$. By (8) we have $F(1)=-B_s$. In particular if $dH/dr>0$, the exceptional multiplier is strictly below 1 and positive. Here $dr/ds>0$. If $dH/dr<0$, it exceeds 1.

In the first case a power of the section return is a contraction in a small neighborhood. Successive return points converge exponentially and the errors in their successive return times relative to the period multiple are summable. Continuous dependence on the bounded intervals between returns gives orbital asymptotic stability with a limiting phase. Nearby initial segments off the section reach it near the long return time by transversality. Using the same argument at translated points, or flowing them forward to this section, gives an open neighborhood of the compact orbit. This argument tests the actual sign at every nondegenerate slope, however small, without comparing a high-order coefficient to a low-order error in a multiplier.

## 12. Prescribing the even coefficients of the delay

Write the angular Fourier equations for the profile $y$ with $y_{\pm1}=r$ as
$$
 D_j(\Omega,\theta)y_j=[R(y)]_j,\qquad
 D_j=1+(d+ij\Omega)e^{ij\theta},\qquad \theta=\Omega H .
$$
Only a finite number of parameter derivatives will be taken. For $j\ne\pm1$ the multiplier at $(\nu,\phi)$ is nonzero, by the modulus argument in Section 3 with $\sqrt{d^2+4\nu^2}>1$. Taylor coefficients in $r$ may therefore be computed successively. At order $n$ on the nonresonant modes the nonlinear term uses only profile coefficients of orders $<n$. The first-order profile is $X=2\cos t$ supported on $\pm1$, so changes in the multiplier involve only orders through $n-2$ of the frequency and angle for those nonresonant equations. Inductively each profile coefficient of order $n$ is a trigonometric polynomial supported on $|j|\le n$. For the resonant equation the term at order $n$ determines the changes $p,q$ at order $n-1$ of $\Omega,\theta$ through the invertible real map
$$
 (p,q)\longmapsto -\nu p-i(dp+q).
$$
All previously determined terms are kept fixed. These computations use Taylor coefficients of the actual smooth solutions from Section 10.

At second order the profile has constant and second coefficients $2b/(1+d)$ and $b\zeta^2/(d+2i\nu+\zeta^2)$ with $\zeta=-d-i\nu$. At third order the right side of the resonant equation is
$$
 \begin{aligned}
 C&=2b^2\left(\frac{2}{1+d}+\frac{\zeta^2}{d+2i\nu+\zeta^2}\right)+3e\\
  &=\epsilon+b^2\frac{(1-d)(7-8d)+4i(1-d)\nu}{(1+d)(5-4d)},
  \qquad \epsilon=3(e+b^2)=-\tfrac12 ST(0).
 \end{aligned}
$$
Thus the coefficient of $r^2$ in $H=\theta/\Omega$ is
$$
 h_1=\frac{(P+d)\operatorname{Re}C-\nu\operatorname{Im}C}{\nu^2}
 =\frac{P+d}{\nu^2}
 \left(\epsilon+\frac{b^2(1-d)}{(1+d)(5-4d)}g(d)\right). \tag{9}
$$
This also gives the subcritical sign in the specific example of Section 1. Direct differentiation gives
$$
 g'(d)=-8+\frac{4(3d(P+d)+2\nu^2)}{(P+d)^2}<0,
$$
since $2P^2+dP+d^2-2>0$. As $g(0)>0$ and $g(1-)=-1$, the threshold in Section 9 follows. Strictly negative Schwarzian requires $\epsilon>0$. At $d=9/10$, $b=1$ the transition occurs at
$$
 \epsilon_*=\frac{1+20\nu^2/(P+d)}{133}=0.01155854246\ldots ,
$$
above the value $1/400$ in Section 1.

**Triangular dependence.** For any $j\ge2$ change the coefficient of $u^{2j+1}$ in $R$ by $\delta$ while all lower ones are fixed. The computation above leaves all delay coefficients through order $2j-2$ fixed. The resonant equation at order $2j+1$ changes on the right by the real quantity $\delta\binom{2j+1}{j}$, the first Fourier coefficient of $\delta X^{2j+1}$. Therefore the coefficient $h_j$ of $r^{2j}$ in $H$ changes by exactly
$$
 \frac{P+d}{\nu^2}\binom{2j+1}{j}\delta . \tag{10}
$$
Higher coefficients of $R$ have no effect on this value. This argument applies whether or not earlier delay coefficients vanish.

**Global realization.** Fix $d>d_*$, $b=1$ and define
$$
 w(u)=1+u+\tfrac{\epsilon}{2}u^2+\sum_{j=2}^m L_j u^{2j}
            +A u^{2m+2},\qquad
 T(u)=\int_0^u w(v)^{-2}\,dv .
$$
Here $A$ is a constant unrelated to the coordinate in (7). The Taylor expansion at zero has exactly the specified $b,\epsilon$. Changing $L_j$ by $\Delta$ changes $R$ first at degree $2j+1$, by $2\Delta/(2j+1)$ there. Thus (9) tunes $h_1$ near zero with $\epsilon$ near the strictly positive transition value. Equations (10) then tune $h_2,\ldots,h_m$ successively to arbitrary prescribed finite values. Dependence on the targets is smooth. These computations only use the germ near zero, so they can be made before choosing $A$.

For a compact neighborhood of targets with $\epsilon>0$, $w$ and $w''$ before adding the last monomial are uniformly positive on a neighborhood of zero. Outside that neighborhood, the negative parts divided respectively by $u^{2m+2}$ and $(2m+2)(2m+1)u^{2m}$ are uniformly bounded. A single sufficiently large $A>0$ gives $w,w''>0$ on the whole line for all those targets. Consequently $T$ is bounded, analytic, strictly increasing and
$$
 ST=-2w''/w<0 .
$$
Choose $K>\sup T/d$ positive and set $f(x)=K-T(x-K)/d$, $h=dH$. This is a bounded, strictly positive, strictly decreasing analytic S-map with fixed point $K$. Translation and rescaling as in Section 2 give (2). The small oscillations correspond to positive solutions of (1).

## 13. Many orbits for one feedback and one delay

Put
$$
 Q(x)=\prod_{j=1}^m(x-j),\qquad
 Q(x)-Q(0)=\sum_{j=1}^m c_j x^j.
$$
For a small positive parameter $\sigma$ set the targets $h_j=c_j\sigma^{2(m-j)}$ in Section 12. They approach $(0,\ldots,0,1)$ as $\sigma\downarrow0$, so one can work in a fixed neighborhood with the same constant $A$. The even Taylor expansion from Section 10 gives, uniformly near $x=1,\ldots,m$,
$$
 \frac{H(\sigma\sqrt{x})-P}{\sigma^{2m}}
   =Q(x)-Q(0)+O(\sigma^2)
$$
also in the first derivative with respect to $x$. Indeed the uniform remainders in $r$ and their first derivatives have orders $2m+2$ and $2m+1$, by joint smoothness on a fixed neighborhood of the limiting parameters.

Choose the single delay
$$
 H=P-Q(0)\sigma^{2m}=P+(-1)^{m+1}m!\,\sigma^{2m}.
$$
Each simple zero $j$ of $Q$ gives a solution $x_j=j+O(\sigma^2)$ of the delay equation for the branch, by opposite signs at the ends of small disjoint neighborhoods and a derivative bounded away from zero there. These are distinct orbits because the magnitude of the first Fourier coefficient is invariant under translation. The sign of $dH/dr$ at the $j$-th orbit is the sign of $Q'(j)$, namely $(-1)^{m-j}$. Thus for odd $m$ the odd indices give attracting orbits, and for even $m$ the even indices do. All are slowly oscillating by Section 10. Section 11 proves stability in the full continuous-history space at the positive slopes.

For $m=3$ this takes $h_1=11\sigma^4$, $h_2=-6\sigma^2$, $h_3=1$ and $H=P+6\sigma^6$. The two attracting orbits have disjoint open basins. For $m=2$, $h_1=-3\sigma^2$, $h_2=1$ and $H=P-2\sigma^4$, with an attracting periodic orbit and an attracting equilibrium. Both constructions persist at nearby delays for each fixed sufficiently small $\sigma$, since the intersections are transverse. This proves the multiplicity theorem and supplies the claimed counterexamples to both parts of the proposed S-map dichotomy.

## 14. Three explicit rational examples

The preceding construction used an unspecified sufficiently small parameter. Here are specific rounded instances, verified without any bound on its Taylor remainders. In Section 12 take $d=9/10$, $K=2$ and
$$
 \begin{aligned}
 P_b&=6.172581371221286550191524667072949260485006304,\\
 H&=P_b+(-1)^{m+1}m!\,10^{-10m},\qquad h=dH,\\
 w(u)&=1+u+\sum_{j=1}^m w_{2j}u^{2j}+100u^{2m+2}.
 \end{aligned}
$$
In each list the entries are $w_2,w_4,\ldots,w_{2m}$. Every decimal in the parameter specification is exact.

* For $m=2$ take
$$
 \begin{aligned}
 w_2&=0.005779271228330135924129899945813966,\\
 w_4&=0.00544798307997954387440049 .
 \end{aligned}
$$
* For $m=3$ take
$$
 \begin{aligned}
 w_2&=0.005779271232359782034165202007497038,\\
 w_4&=-0.00126809376901838856549874,\\
 w_6&=0.0037156099519048 .
 \end{aligned}
$$
* For $m=4$ take
$$
 \begin{aligned}
 w_2&=0.005779271232359782032687665100354250,\\
 w_4&=-0.00126809376498874245555394,\\
 w_6&=0.0010291792111959,\\
 w_8&=-0.00119593394 .
 \end{aligned}
$$

The feedback in (1) is $f(x)=2-d^{-1}\int_0^{x-2}w(v)^{-2}\,dv$. To check its admissibility, `cycles.py` compares absolute coefficient sums. For $|u|\le1/2$ the intermediate terms beyond $1+u$ before the last monomial cost less than $0.01$ in $w$, and the negative terms in $w''$ cost less than $2w_2$. For $|u|\ge1/2$ those intermediate terms in $w$ cost less than $99|u|^{2m+2}$, by comparison at $1/2$. This gives $w>1+u+|u|^{2m+2}>0$ there. The last monomial in $w''$ likewise dominates the other nonconstant contributions. Thus $w,w''>0$. On $[0,1]$ use convexity to get $w\ge1$ and on $[1,\infty)$ use $w\ge99u^{2m+2}$ by comparison at 1. Hence $T(\infty)<1+1/99^2$ and $f>0$.

The full precision enclosure of $P$ in the rational checker verifies the asserted strict side of the crossing. For $m=3$ exactly one pair is unstable. In fact for a characteristic root with real part $u\ge0$ and positive imaginary part $v$, we need $v=\sqrt{e^{-2Hu}-(d+u)^2}$. As $u$ increases from zero to the first zero of the radicand, $Hv+\arctan(v/(d+u))$ decreases strictly from just above $\pi$ and below $3\pi$ to zero. This gives exactly one such root. It is simple, and the same projection and expanding-cone argument as in Section 10 applies. For $m=2,4$ the equilibrium is exponentially stable by Section 2.

**Orbit tests.** Use the proof of Sections 7–8 with $N=16$, $J=34$, ball radius $10^{-52}$ and 620 bits. To avoid a clash with the index $m$, call the unchanged profile bound $m_0=0.0002$. The recurrence uses all coefficients $c_j$ of $w^2$. For $g_0=1$, $g_j=-\sum_{k=1}^j c_k g_{j-k}$, use $\sum_{k\ge1}|c_k|4^{-k}<1$ to get $|g_j|\le4^j$. Replace 3 by 4 in $t,M_0,M_2$ in Section 7, with $t=4m_0$. Replace the bound 7 on $|d+ik\Omega|$ for finite nonresonant modes by 10, and the second derivative bound $1.5\cdot10^6$ by $3\cdot10^6$. The Hessian bound is still below 200.

A Taylor polynomial from `design.py` followed by two finite Newton steps produces the dyadic trial centers. Only the subsequent inequalities certify orbits. For each of the $m$ choices $j=1,\ldots,m$ at fixed feedback and delay the checker verifies
$$
 |10^{10}a^2-j|<0.1,\qquad
 \sum_{|k|\ne1}|y_k|<10^{-8},\qquad
 Y<10^{-53},\qquad Z<0.1 .
$$
The amplitude intervals are disjoint, and the root and derivative estimates of Section 8 again imply slow oscillation. The next two sections verify their stability directly, without using the asymptotic predictions of Section 13.

## 15. Isolating the relevant Floquet exponents

This test applies both to Section 8 and to all nine solutions of Section 14. We now use $t$ for time in (2). Write $G=R'(y)$ for the angular profile, $\|G\|_{\mathcal W}<0.001$, and $\mathcal T=2\pi/\Omega$ for the least period. The linear variational equation is
$$
 v'(t)+dv(t)+v(t-H)=G(\Omega(t-H))v(t-H).
$$
Its period map is compact on continuous histories because $\mathcal T>H$. A nonzero eigenvalue $\mu$ gives $v(t+\mathcal T)=\mu v(t)$ by uniqueness. Choose $e^{\lambda\mathcal T}=\mu$ with $|\operatorname{Im}\lambda|\le\Omega/2$. Then $v(t)=e^{\lambda t}p(\Omega t)$, with $p$ periodic and smooth by bootstrapping the equation. It has absolutely summable Fourier coefficients. Substitution gives
$$
 D_k(\lambda)p_k=(G*p)_k,\qquad
 D_k(\lambda)=1+(d+\lambda+ik\Omega)e^{H(\lambda+ik\Omega)} . \tag{11}
$$
Conversely a nonzero summable solution of (11) gives a classical solution because $|D_k(\lambda)|$ grows linearly at high frequency. We use both positive and negative modes over the complex numbers.

**Localization.** The checks imply $0.435<\Omega<0.436$, $|\Omega-\nu|<10^{-7}$, $6<H<6.2$ and $|H-P|<10^{-7}$. If $\operatorname{Re}\lambda=\alpha\ge0$, at an index maximizing $|p_k|$ we have $|D_k(\lambda)|<0.001$. For $|k|\ge2$ its modulus is at least $\sqrt{d^2+(1.5\Omega)^2}-1>0.1$. For $k=0$ the product added to 1 has argument within $6.2(0.218)+0.218/d<1.6$ of zero. Its distance to $-1$ is greater than $0.99$.

It follows that $k=\pm1$. Put $u=|k\Omega+\operatorname{Im}\lambda|$. The modulus gives $d e^{6\alpha}<1.001$, hence $\alpha<0.018$. Since $0.2175<u<0.654$, the phase is in $(0,2\pi)$ and must satisfy
$$
 |Hu+\arctan(u/(d+\alpha))-\pi|<0.002 .
$$
Indeed the disk of radius $0.001$ about $-1$ subtends a half-angle $\arcsin(0.001)<0.002$. Compare with $P\nu+\arctan(\nu/d)=\pi$. The expression in $u$ has derivative at least $H$ and the change due to $\alpha$ is at most $\alpha/d$. Thus $|u-\nu|<0.0037$, $|\operatorname{Im}\lambda|<0.004$ and $|\lambda|<0.02$.

For $k=\pm1$ the checks give $|D_k(0)|<10^{-5}$ and $7<|D_k'(0)|<8$, with derivatives now taken in $\lambda$. On $|\lambda|\le0.02$,
$$
 |D_k''(\lambda)|\le e^{0.02 H}
 \left(2H+H^2(|d+ik\Omega|+0.02)\right)<100 .
$$
Consequently $|D_k(\lambda)|\ge 7|\lambda|-50|\lambda|^2-10^{-5}$, which exceeds $0.001$ on $0.002\le|\lambda|\le0.02$. All possibly nondecaying exponents in the selected strip therefore satisfy $|\lambda|<0.002$.

**The two resonant modes.** On this closed disk let $Q$ remove $\pm1$, and $L_k=1/D_k(\lambda)$ for the other modes. We have $|L_k|\le5$ since for $|k|\ge2$,
$$
 |D_k(\lambda)|\ge e^{-0.002H}\left(\sqrt{d^2+4\Omega^2}-0.002\right)-1>0.2
$$
and for $k=0$ direct comparison with $1+d$ suffices. For each pair $(p_1,p_{-1})$ solve $Qp=LQ(G*p)$ by contraction, with factor at most $0.005$. Dependence on $\lambda$ is holomorphic, by uniform convergence or the Neumann series. The inverse multipliers are holomorphic in operator norm on a neighborhood of the disk, by uniform decay at high index. Insert this solution into the remaining two rows of (11) brought to the left. The resulting two-by-two matrix $\mathcal B(\lambda)$ differs from $\operatorname{diag}(D_1,D_{-1})$ in column sum norm by at most $0.001/(1-0.005)$.

On $|\lambda|=0.002$ each diagonal modulus is greater than $0.013$ by the lower bound above and less than $0.0163$ by the corresponding upper bound. Replacing $G$ by $tG$ for $0\le t\le1$ cannot make the matrix singular there. The determinant $\mathcal D=\det\mathcal B$ thus has exactly two zeros counted with multiplicity inside, by the argument principle. At $t=0$ each $D_{\pm1}$ has exactly one zero by comparison with $D_{\pm1}'(0)\lambda$ on that circle. One zero of $\mathcal D$ at $t=1$ is exactly $\lambda=0$ by time translation.

## 16. Direct sign test and stability in history space

For real $\lambda$ the matrix respects conjugate symmetry. Use coordinates $(\operatorname{Re}p_1,\operatorname{Im}p_1)$ with $p_{-1}=\overline{p_1}$. This is a fixed similarity after complexification, so the real determinant is $\mathcal D$. Let $A(\lambda),B(\lambda)$ be the first complex outputs for $p_1=1,i$ respectively. Then $\mathcal D=\operatorname{Im}(\overline A B)$ on the real axis. The translation solution has $p_1=ia$ up to a nonzero real factor, so $B(0)=0$ exactly. We use
$$
 \mathcal D(\lambda)=c_1\lambda+c_2\lambda^2+\cdots,\qquad
 c_1=\operatorname{Im}(\overline{A(0)}B'(0)).
$$

**Checking the two columns.** The script `floquet.py` uses the polynomial derivative $\bar G=(R^J)'(\bar y)$ from the orbit test. In the notation of Sections 7–8,
$$
 \|G-\bar G\|_{\mathcal W}\le\delta=\eta_1+2r M_2,\qquad
 \|G\|_{\mathcal W}\le M_1 .
$$
For each input let $\tilde p,\tilde q$ be trial vectors of finite support through $N$ for $p(0)$ and $p'(0)$. Their first modes are exact and fixed, with zero first modes for the derivative. The code obtains them from finite linear solves, then takes exact midpoints. Put $f=\bar G*\tilde p$ and $g=\bar G*\tilde q$, formed without truncating the products. At zero, $|L'_k|\le500$ on $Q$ by direct differentiation. For $|k|\ge2$ the Section 7 frequency bound is even stronger than needed since it includes a factor $|k|$, and at zero index use $(1+Hd)/(1+d)^2$.

Let $\Pi_Q$ retain $|k|\le N$ excluding $\pm1$, and use subscripts $>N$ for $|k|>N$. All norms in the following estimates are Fourier norms. For the actual frequency enclosed by the orbit test set
$$
 \begin{aligned}
 r_p&=\|\Pi_Q(\tilde p-Lf)\|+5(\|f_{>N}\|+\delta\|\tilde p\|),\\
 e_p&=2r_p,\qquad b_p=\delta\|\tilde p\|+M_1 e_p,\\
 r_q&=\|\Pi_Q(\tilde q-L'f-Lg)\|+500(\|f_{>N}\|+b_p)\\
    &\hspace{25mm}+5(\|g_{>N}\|+\delta\|\tilde q\|),\\
 e_q&=2r_q,\qquad b_q=\delta\|\tilde q\|+M_1 e_q .
 \end{aligned}
$$
The inverse of $I-LQ(G*\,\cdot\,)$ has norm at most $1/(1-5M_1)<2$. Thus the first equation bounds $\|p(0)-\tilde p\|$ by $e_p$. Differentiating the tail equation bounds $\|p'(0)-\tilde q\|$ by $e_q$ using the already controlled error $b_p$ in $G*p(0)$. The column and derivative for input $h=1,i$ lie within $b_p,b_q$ respectively of $D_1(0)h-f_1$ and $D_1'(0)h-g_1$. This calculation uses the full complement, independently of any sign of a finite Newton determinant.

**Recovering the second exponent.** On the circle of radius $0.002$ the column sum norm of $\mathcal B$ is below $0.02$, so $|\mathcal D|\le0.02^2$. Also $|B|\le0.0163+2(0.001/0.995)<0.02$ there, using the input $(i,-i)$. Cauchy's bound gives
$$
 |c_2-\operatorname{Im}(\overline{A'(0)}B'(0))|\le5000|A(0)|.
$$
The computed sign also agrees with the negative of the finite residual Jacobian determinant sign in every case. This last comparison is a diagnostic only. The interval checks give $0<|c_1|<10^{-6}$ and $50.1<c_2<50.9$. On $|\lambda|\le10^{-7}$ the sum from degree three onward is bounded by
$$
 \frac{50000 |\lambda|^3}{1-|\lambda|/0.002}
 \le0.006|\lambda|^2 .
$$
The quotient $\mathcal D(\lambda)/\lambda$ has opposite signs at $\pm10^{-7}$. Its one zero in this interval is real, simple, and lies in
$$
 \lambda_2\in\frac{-c_1}{c_2+[-0.006,0.006]} .
$$
The count in Section 15 leaves no other zeros in the larger disk. In particular the sign of $\lambda_2$ is the opposite of the sign of $c_1$.

**Returning to the period map.** A simple zero of $\mathcal D$ gives a one-dimensional kernel. At $\lambda=0$ it also excludes a generalized eigenvector for the translation multiplier 1. Indeed, such a vector would give a solution $v(t+\mathcal T)=v(t)+p(\Omega t)$ with $p$ a nonzero translation mode. Subtracting $(t/\mathcal T)p(\Omega t)$ leaves a periodic function $q(\Omega t)$. Write $\mathcal F(\lambda)$ for the full operator on the left of (11) minus its right side. Substitution gives
$$
 \mathcal F(0)q=-\mathcal F'(0)p/\mathcal T .
$$
This follows as well by differentiating $e^{\lambda t}p(\Omega t)$ at zero. The row multipliers used in (11) contribute no extra term because $p$ is in the kernel. All these periodic functions are smooth. Eliminating the complement gives precisely
$$
 \mathcal B(0) q_{\pm1}=-\mathcal B'(0) p_{\pm1}/\mathcal T ,
$$
since the derivative of the complement solution at fixed first modes solves the differentiated complement equation. This is impossible for a simple determinant zero. In a basis with first vector $p_{\pm1}$, the first column vanishes at zero and the claimed equation puts its derivative in the span of the second, forcing the determinant derivative to vanish.

When $\lambda_2<0$, every multiplier except the simple translation multiplier has modulus below one. A section transverse to the periodic orbit removes this simple eigendirection. The derivative of the local return map is the period derivative projected along the orbit's velocity onto the section, hence conjugate to the quotient by that direction. This follows by differentiating the return condition. The map is continuously differentiable since the period exceeds a delay and the velocity history is nonzero. Compactness gives a gap in the remaining spectrum. The contraction-of-a-power argument of Section 11 proves orbital asymptotic stability with asymptotic phase. When $\lambda_2>0$, the section derivative has an expanding multiplier $e^{\lambda_2\mathcal T}$. Its unstable spectral space gives instability by the same cone argument as in Section 10, using an equivalent norm contracting the inverse on the expanding space. If necessary use a power of the return map. Local instability on a transverse section implies orbital instability, since the orbit meets a sufficiently small section neighborhood only at its base point and the return is continuous.

## 17. Results and reproducibility

Here $a$ is the positive first Fourier coefficient in Section 7. The following entries are rounded summaries. The scripts report enclosing intervals for $a$, the period and the second exponent in scaled time.

| Example | $10^5 a$ | $\lambda_2$ approximately | Orbit |
|:---|---:|---:|:---|
| Arctangent (1) | 6.018212 | $9.24\cdot10^{-12}$ | Unstable |
| $m=2$, first | 1.000002 | $7.57\cdot10^{-23}$ | Unstable |
| $m=2$, second | 1.414203 | $-1.51\cdot10^{-22}$ | Attracting |
| $m=3$, first | 0.999997 | $-1.51\cdot10^{-32}$ | Attracting |
| $m=3$, second | 1.414273 | $1.51\cdot10^{-32}$ | Unstable |
| $m=3$, third | 1.731929 | $-4.54\cdot10^{-32}$ | Attracting |
| $m=4$, first | 1.000023 | $4.54\cdot10^{-42}$ | Unstable |
| $m=4$, second | 1.413754 | $-3.04\cdot10^{-42}$ | Attracting |
| $m=4$, third | 1.733887 | $4.54\cdot10^{-42}$ | Unstable |
| $m=4$, fourth | 1.998173 | $-1.78\cdot10^{-41}$ | Attracting |

In particular the $m=3$ example has an unstable equilibrium and at least two attracting slowly oscillating periodic orbits for the same analytic feedback and delay. The $m=4$ example has an exponentially stable equilibrium as well as two attracting periodic orbits. These rates are extremely small. A forward simulation over an ordinary observation window would have essentially no power to distinguish their signs.

For the first proof run `python3 -I verify.py` with Python 3.12. For the other numerical checks put `orbit.py`, `cycles.py`, `floquet.py` and `design.py` in one directory and run `python3 orbit.py` and `python3 cycles.py` with `python-flint==0.9.0`. Keep assertions enabled. The only required input data are the constants in the files. Running `python3 design.py` shows the higher precision targets before rounding. The first proof and the analytic multiplicity argument are independent of this extra numerical software. An optional check in `algebra.py` uses SymPy to verify the symbolic identities.

**Scope and credit.** This note addresses the general conjectures cited in Section 1. It is a proposed mathematical result submitted for scrutiny, with no claim of formal verification or priority. The two specific equations in the project have separate arguments for attraction. The history-coordinate method here develops the one in the [critical dynamics supplement](https://github.com/0thomas/left-to-solve-biology/blob/73ff13b221ceeb197ee2dc09ede5d79087b1de51/notes/nicholson-blowflies-smith-conjecture/0thomas-2.md). That supplement explains the contributions of previous desk participants, including woud420's [candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e). The present counterexamples use different feedback functions. Offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Reproduction files

Save each Python block under its heading. Numerical intervals below are ball enclosures. The decimal example parameters in the source files are exact mathematical inputs.

### verify.py

```python
"""Exact finite checks for the shifted arctangent S-map example.
Python standard library only. See PROOF.md for the analytic steps.
No approximate solution or numerical continuation is required.
"""

from fractions import Fraction as Q
from math import isqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions.")


# A lower and upper pair for atan(1/sqrt(k))*sqrt(k).
def reduced_atan(k):
    assert k > 1
    lower = sum(Q((-1) ** j, (2 * j + 1) * k**j) for j in range(60))
    return lower, lower + Q(1, 121 * k**60)


def show(label, lo, hi, n):
    assert 0 < lo <= hi
    B = 10**n
    a = lo * B // 1
    b = -((-hi * B) // 1)

    def fixed(x):
        return f"{x//B}.{x%B:0{n}}"

    print(label, f"[{fixed(a)}, {fixed(b)}]")
    return a, b


d = Q(9, 10)
n2 = 1 - d * d
assert n2 == Q(19, 100)
eps = Q(1, 400)
H = Q("6.17258137")
h = d * H
assert h == Q("5.555323233")
B = 10**85
l = isqrt(19 * B**2)
assert l * l < 19 * B**2 < (l + 1) ** 2
v0 = Q(l, 10 * B)
v1 = Q(l + 1, 10 * B)
x, y = reduced_atan(25)
s, t = reduced_atan(239**2)
pi0 = 16 * x / 5 - 4 * t / 239
pi1 = 16 * y / 5 - 4 * s / 239
u, v = reduced_atan(19)
f0 = pi0 - 2 * v / (10 * v0)
f1 = pi1 - 2 * u / (10 * v1)
P0 = f0 / v1
P1 = f1 / v0
show("Critical delay P", P0, P1, 55)
hd0, hd1 = show("Damping-one critical delay", d * P0, d * P1, 45)
show("Detuning P-H", P0 - H, P1 - H, 28)
assert Q("0.435") < v0 < v1 < Q("0.436")
assert 3 < pi0 < pi1 and 2 < f0 < f1 < Q("2.7")
assert 6 < H < Q("6.17258137122128655019") < P0 < P1 < Q("6.17258137122128655020") < 7
assert P1 - H < Q("0.000000002")


# a+ib*nu represented by (a,b), over Q
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0] * y[0] - n2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


z = (-d, Q(-1))
assert add((d, Q(1)), z) == (0, 0)
z2 = mul(z, z)
b0 = 2 / (1 + d)
b2 = (Q(59, 133), Q(10, 133))
assert mul(b2, add((d, 2), z2)) == z2
assert b0 < 2 and (2 - b0) ** 2 > 4 * (b2[0] ** 2 + n2 * b2[1] ** 2)
F = 2 * (b0 + b2[0]) - 3 + eps
G = 2 * b2[1]
assert (F, G) == (Q(-267, 53200), Q(20, 133))
assert F < 0 < G
print("First harmonic coefficient", str(F), "+ i*nu*", str(G))

p0, p1 = Q("0.01"), Q("0.02")
q0, q1 = -Q("0.1"), -Q("0.05")
r = Q(1, 10000)
# Bound for every H in [P-2e-9,P). Also display the tighter bounds for H above.
assert (Q("0.436") * Q("0.000000002") / (6 * p0 - q1)) < r**2
rho2min = v0 * (P0 - H) / (H * p1 - q0)
rho2max = v1 * (P1 - H) / (H * p0 - q1)
assert Q("0.000048") ** 2 < rho2min < rho2max < Q("0.000070") ** 2
show("Squared first Fourier amplitude", rho2min, rho2max, 22)
assert v1 + p1 * r**2 < Q(1, 2)
assert f0 + q0 * r**2 > 0 and f1 + q1 * r**2 < Q("2.7")
assert d * d + 4 * n2 > Q(5, 4) ** 2
# For m>=2, (sqrt(d^2+m^2*nu^2)-1)/m increases.
assert 1 + d > Q(1, 5)
assert 2 * p1 + 2 * abs(q0) * (d + 2 * v1) < 1
assert abs(q0) ** 2 / 2 + p1 * abs(q0) < 1

# Wiener series estimates, majorizing |r_j| <= beta^(j-1).
beta = Q("1.01")
assert 1 + eps < beta**2
M = Q("2.001")
assert 2 + 3 * r < M
t = beta * M * r
assert t < 1


def tails(j):
    return beta ** (j - 1) * M**j / (1 - t)


assert tails(3) < 9 and tails(4) < 17 and tails(5) < 34
assert beta**3 < Q("1.04")
assert beta * M * (2 - t) / (1 - t) ** 2 < 5
assert (M + 2) * 3 + 9 < 22
assert 5 * 22 + 100 * r < 111
assert 2 + 111 * r < 3 and 5 * 5 * r < 1
# Sup bounds of the even correction and the odd resonant part.
assert 3 * (M * M + 2 * M + 4) < 37
assert 4 * 111 + 9 + 37 + 17 < 510
assert 5 * 510 + 100 < 2700
assert 3 * 4 * 111 + 3 * 2 * 9 + 27 * r < 1400
assert Q("1.04") * 3 * (M**3 + 2 * M**2 + 4 * M + 8) < 102
assert 4 * 2700 + 2 * 3 * 111 + 1400 + 102 + 34 < 14000
assert (14000 + 1) * r * r < Q("0.00015")
err = Q("0.00015")
pm = (-F - err) / v1
px = (-F + err) / v0
qm = -G * v1 - d * px - err
qx = -G * v0 - d * pm + err
assert p0 < Q("0.0111") < pm < px < Q("0.0119") < p1
assert q0 < Q("-0.0764") < qm < qx < Q("-0.0754") < q1
print("Brouwer image contained strictly in the rectangle.")
show("p", pm, px, 12)
show("-q", -qx, -qm, 12)
# Critical equation crossing and signs in time.
assert 4 + 22 * r < 5 and 8 * 5 == 40
a = Q("0.01")
assert 2 * (a - a**3 / 6) > 3 * r
assert 2 * (1 - a * a / 2) > 40 * r
assert pi0 - 2 * a > f1
assert 3 * r < 2 and 2 - r * M > 0
assert 2 * Q("0.000048") - 3 * r * r > Q("0.000095")
assert 2 * Q("0.000070") + 3 * r * r < Q("0.000141")
assert 14 < 2 * pi0 / (v1 + r * r * p1) < 2 * pi1 / v0 < 15
assert 12 < d * 2 * pi0 / (v1 + r * r * p1) < d * 2 * pi1 / v0 < 14
print(
    "Nonzero mode, positive shifted orbit, simple zeros and slow oscillation verified."
)


# Unique zero of g(d), using its analytic monotonicity in Section 12.
def threshold_at(d):
    k = (1 + d) / (1 - d)
    x0 = Q(isqrt((k * B * B) // 1), B)
    x1 = x0 + Q(1, B)
    assert x0 * x0 < k < x1 * x1
    r0, r1 = reduced_atan(k)
    P0 = (pi0 - 2 * r1 / x0) / ((1 - d) * x1)
    P1 = (pi1 - 2 * r0 / x1) / ((1 - d) * x0)
    return 7 - 8 * d - 4 * (1 - d * d) / (P0 + d), 7 - 8 * d - 4 * (1 - d * d) / (
        P1 + d
    )


dstar = Q("0.851185565812210640715635758970")
assert threshold_at(dstar)[0] > 0 > threshold_at(dstar + Q(1, 10**30))[1]
show("Direction threshold d*", dstar, dstar + Q(1, 10**30), 30)
assert (
    Q("0.01155854246471956")
    < (1 + 20 * n2 / (P1 + d)) / 133
    < (1 + 20 * n2 / (P0 + d)) / 133
    < Q("0.01155854246471957")
)


print("All exact checks passed.")
assert hd1 == hd0 + 1
print(
    json.dumps(
        {"delay": str(h), "critical_numerators": [hd0, hd1], "denominator": 10**45}
    )
)
```

### orbit.py

```python
"""Independent a posteriori Fourier proof for the explicit arctangent example.

Uses python-flint 0.9.0. All inequalities are comparisons of rigorous balls.
See PROOF.md for the norm, operator, analytic tail and contraction proof.
"""

from flint import acb_poly as F, arb as R, acb as C, arb_mat as Matrix, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 420
I = C(0, 1)
d = R(9) / 10
H = R(617258137) / 10**8
N = 12
J = 25
n = 2 * N + 1
r = R(10) ** -24
m = R(2) / 10000


def upper(z):
    return z.abs_upper()


def l1(items):
    return sum(map(upper, items), R(0))


def vector(col):
    return Matrix([[a] for a in col])


def at(x, j):
    if j < 0:
        return at(x, -j).conjugate()
    if j == 0:
        return C(x[2])
    if j == 1:
        return C(x[1])
    return C(x[2 * j - 1], x[2 * j])


def value(column):
    # Taylor expansion by the reciprocal quadratic recurrence, rather than arctangent series.
    Z = F([at(column, j) for j in range(-N, N + 1)])
    P = F([1])
    total = [C(0)] * (2 * N * J + 1)
    der = [C(0)] * (2 * N * (J - 1) + 1)
    g = [R(1), R(-2)]
    while len(g) < J:
        g.append(-2 * g[-1] - (R(401) / 400) * g[-2])
    for j in range(1, J + 1):
        P *= Z
        if j >= 2:
            q = -g[j - 1] / j
            kp = P * q
            for k in range(-j * N, j * N + 1):
                total[k] += kp[k + j * N]
        if j < J:
            kp = P * (-g[j])
            for k in range(-j * N, j * N + 1):
                der[k] += kp[k + j * N]
    return total, der


def symbol(omega, k):
    arg = (I * k * omega * H).exp()
    z = d + I * k * omega
    b = 1 + z * arg
    g = I * k * arg * (1 + H * z)
    if k == 1:
        return b, g
    return 1 / b, -g / (b * b)


def data(x):
    Y, D = value(x)
    w = x[0]
    table = [symbol(w, k) for k in range(N + 1)]

    def row(k, h):
        # Residual when h is None. Otherwise differentiate along real basis vector h.
        L, Lw = table[k]
        if h is None:
            return L * x[1] - Y[k] if k == 1 else at(x, k) - L * Y[k]
        if h == 0:
            return Lw * x[1] if k == 1 else -Lw * Y[k]
        if h == 1:
            dy = D[k - 1] + D[k + 1]
        elif h == 2:
            dy = D[k]
        elif h % 2:
            j = (h + 1) // 2
            dy = D[k - j] + D[k + j]
        else:
            j = h // 2
            dy = I * (D[k - j] - D[k + j])
        if k == 1:
            return L * (h == 1) - dy
        if k == 0:
            direct = C(int(h == 2))
        else:
            direct = C(int(h == 2 * k - 1), int(h == 2 * k))
        return direct - L * dy

    def column(h):
        y = [row(k, h) for k in range(N + 1)]
        assert y[0].imag.contains(0)
        return [y[1].real, y[1].imag, y[0].real] + [
            z for v in y[2:] for z in [v.real, v.imag]
        ]

    residual = vector(column(None))
    jac = Matrix([column(j) for j in range(n)]).transpose()
    return residual, jac, Y, D, table


def center():
    # The starting point only initializes a search for a finite approximate zero.
    x = [R(0)] * n
    x[0] = R("0.4358898944").mid()
    x[1] = R("0.000060").mid()
    x[2] = R("0.0000000038").mid()
    x[3] = R("0.0000000016").mid()
    x[4] = R("0.00000000012").mid()
    for _ in range(10):
        res, jac, *_ = data(x)
        delta = jac.solve(res)
        x = [(x[k] - delta[k, 0]).mid() for k in range(n)]
    assert all(t.is_finite() and t.is_exact() for t in x)
    return x


def verify(x):
    root, invdata, Y, D, table = data(x)
    inv = invdata.inv()
    sizes = [l1(inv[i, k] for i in range(n)) for k in range(n)]
    K = max(map(upper, sizes))
    assert all(upper(s) <= K for s in sizes)
    assert K < 15250000000
    high = R(1) / 2
    low = R(435) / 1000
    assert low < x[0] - r < x[0] + r < high
    assert d * d + 4 * low**2 > R(5) ** 2 / 16
    assert H < 7 and d < 1
    norm = l1(at(x, k) for k in range(-N, N + 1))
    assert norm + 2 * r < m
    assert x[1] - r > 0
    assert x[0] + r < 1
    # Analytic remainders for R and R', valid for all vectors in this ball.
    t = 3 * m
    errR = m * t**J / (1 - t)
    errD = t**J / (1 - t)
    R0 = 3 * m * m / (1 - t)
    R1 = t / (1 - t)
    R2 = 3 / (1 - t) ** 2
    # image defect bound in full l1 norm
    defect = inv * root
    finite = l1(defect[i, 0] for i in range(n)) + 5 * K * errR
    tail = 5 * (l1(Y[k] for k in range(-N * J, N * J + 1) if abs(k) > N) + errR)
    Y0 = finite + tail
    assert Y0 < r / 10
    # Effect of neglected input modes on low output rows at the center.
    spill = R(0)

    def rem(j):
        return (
            l1(D[k] for k in range(-N * (J - 1), N * (J - 1) + 1) if abs(k) >= j) + errD
        )

    for i, mag in enumerate(sizes):
        k = 1 if i <= 1 else 0 if i == 2 else (i + 1) // 2
        scale = R(1) if k == 1 else upper(table[k][0])
        spill += mag * 2 * scale * rem(N + 1 - k)
    # Derivative and second derivative estimates. The frequency is real.
    # L'_k = -D'_k/D_k^2, |D_k|>=|k|/8 for |k|>=2.
    assert 64 * ((1 + H * d) / 2 + H * high) < 500
    assert d + N * high < 7
    assert 64 * (2 * H + H * H * 7) + 1024 * (1 + H * 7) ** 2 / 2 < 1500000
    assert 1 + H * (d + high) < 11 and 2 * H + H * H * (d + high) < 90
    # The 1-mode product D_1(omega) a has two real coordinates.
    Hess = 2 * (90 * m + 22) + 1500000 * R0 + 2000 * R1 + 20 * R2
    assert Hess < 200
    Zfin = K * 10 * errD + spill + K * Hess * r
    Ztail = 500 * R0 + 10 * R1
    Z = Zfin + Ztail
    assert Y0 < R("2.31e-58") and spill < R("0.000204") and Z < R("0.006268")
    assert Z < R(1) / 10 and Y0 + Z * r < r
    v = (1 - d * d).sqrt()
    P = (-d).acos() / v
    assert H < P
    print("Maximum inverse column sum", K.str(10))
    print("Finite defect", finite.str(10), "tail defect", tail.str(10))
    print(
        "Finite derivative bound", Zfin.str(10), "of which incoming tail", spill.str(10)
    )
    print("Tail derivative bound", Ztail.str(10), "total", Z.str(10))
    print("Full l1 contraction proved with radius", r.str(5))
    print(
        "Delay for unit damping",
        (H * d).str(20),
        "versus first crossing",
        (P * d).str(22),
    )
    om = x[0] + R(0, r)
    amp = x[1] + R(0, r)
    print("Scaled angular frequency", om.str(26))
    print("First positive Fourier coefficient", amp.str(26))
    period = 2 * R.pi() * d / om
    correction = l1(at(x, k) for k in range(-N, N + 1) if abs(k) != 1) + 2 * r
    assert abs(period - R("12.9731541133808666432009")) < R("6e-23")
    assert R("0.00006018") < amp < R("0.00006019")
    assert correction < R("7.1e-9")
    assert 2 * amp * R("0.01").sin() > R("1.2e-6") > correction
    assert 2 * amp * R("0.01").cos() > 8 * R0 and om * H < R.pi() - R("0.02")
    import floquet

    c1, c2 = floquet.test(d, H, om, D, errD + 2 * r * R2, R1, N)
    assert c1 * invdata.det() < 0
    assert c1 < 0
    print("Period for unit damping", period.str(26))
    print(
        "Bound on the higher and constant correction",
        correction.str(16),
    )
    print("All rigorous interval checks passed.")


if __name__ == "__main__":
    verify(center())
```

### design.py

```python
"""Design finite Taylor coefficients of the periodic branch and reproduce rational targets.
All printouts used to initialize a search are subsequently verified without the series.
"""

from flint import (
    arb as R,
    acb as C,
    acb_poly as F,
    arb_series as RS,
    acb_series as S,
    ctx,
)
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 620
d = R(9) / 10
v = (1 - d * d).sqrt()
phi = (-d).acos()
P = phi / v
I = C(0, 1)


def jets(w, nmax):
    ctx.cap = nmax + 2
    g = 1 / (RS(w) ** 2)
    coef = [R(0), R(0)] + [-g[j - 1] / j for j in range(2, nmax + 1)]
    theta = [phi] + [R(0)] * nmax
    omega = [v] + [R(0)] * nmax
    y = [F([]), F([1, 0, 1])]
    powers = {(1, 1): y[1]}
    for n in range(2, nmax + 1):
        right = F([])
        for j in range(2, n + 1):
            curr = sum(
                (y[q] * powers[j - 1, n - q] for q in range(1, n - j + 2)), F([])
            )
            powers[j, n] = curr
            right += curr * coef[j]
        coeff = [C(0)] * (2 * n + 1)
        for k in range(n % 2, n + 1, 2):
            D = 1 + (d + I * k * S(omega)) * (I * k * S(theta)).exp()
            rhs = right[n + k] - sum(
                (D[n - j] * y[j][j + k] for j in range(max(k, 1), n)), C(0)
            )
            if k == 1:
                omega[n - 1] = -rhs.real / v
                theta[n - 1] = -rhs.imag - d * omega[n - 1]
            else:
                coeff[n + k] = rhs / D[0]
                coeff[n - k] = coeff[n + k].conjugate()
        y.append(F(coeff))
        powers[1, n] = y[n]
    return RS(theta) / RS(omega), omega, y


def decimal(x, n=60):
    return x.str(n, radius=False)


def design(m, scale, high=100):
    sigma = R(1) / 10**scale
    target = RS([1])
    for j in range(1, m + 1):
        target *= RS([-j, 1])
    w = [R(1), R(1)] + [R(0)] * (2 * m + 1)
    w[-1] = R(high)
    H = P - target[0] * sigma ** (2 * m)
    print("order", m, "scale", scale, "H", decimal(H))
    for j in range(1, m + 1):
        old = jets(w, 2 * j + 1)[0][2 * j]
        factor = (P + d) / v**2 * comb(2 * j + 1, j) * 2 / (2 * j + 1)
        goal = target[j] * sigma ** (2 * (m - j))
        t = (goal - old) / factor
        w[2 * j] = t
        actual = jets(w, 2 * j + 1)[0][2 * j]
        assert actual.contains(goal.mid()) or (actual - goal).contains(0)
        print("w", 2 * j, decimal(t), "coefficient", actual.str(12))
        w[2 * j] = R(decimal(t))
    h, omega, y = jets(w, 2 * m + 5)
    print("next delay terms", h[2 * m + 2].str(8), h[2 * m + 4].str(8))
    return H, w, omega, y


if __name__ == "__main__":
    for m in [2, 3, 4]:
        design(m, 5)
```

### cycles.py

```python
"""Rigorous Fourier and stability tests for three polynomial choices of w.
Requires python-flint 0.9.0. All displayed problem data are exact decimals.
The search depends on the companion design.py, but the proof at each
finite center uses only the frequency, coefficients, and exact problem.
"""

from flint import acb_poly as F, arb as R, acb as C, arb_mat as Matrix, arb_poly, ctx
from design import jets

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 620
I = C(0, 1)
d = R(9) / 10
N = 16
J = 34
n = 2 * N + 1
r = R(10) ** -52
m = R(2) / 10000
targets = {
    2: (
        "6.172581371221286550171524667072949260485006304",
        [
            "0.005779271228330135924129899945813966",
            "0.00544798307997954387440049",
        ],
    ),
    3: (
        "6.172581371221286550191524667078949260485006304",
        [
            "0.005779271232359782034165202007497038",
            "-0.00126809376901838856549874",
            "0.0037156099519048",
        ],
    ),
    4: (
        "6.172581371221286550191524667072949260482606304",
        [
            "0.005779271232359782032687665100354250",
            "-0.00126809376498874245555394",
            "0.0010291792111959",
            "-0.00119593394",
        ],
    ),
}


def configure(order):
    global H, g
    H = R(targets[order][0])
    w = [R(1), R(1)] + [R(0)] * (2 * order + 1)
    w[-1] = R(100)
    for i, c in enumerate(targets[order][1], 1):
        w[2 * i] = R(c)
    assert 2 <= order <= 4 and len(targets[order][1]) == order
    assert R("0.0057") < w[2] < R("0.0058")
    assert all(-R("0.0013") < w[k] < R("0.006") for k in range(4, len(w) - 1))
    # Positivity of w,w'' on [-1/2,1/2], and domination outside.
    last = len(w) - 1
    assert sum(upper(w[k]) / R(2) ** k for k in range(2, last)) < R("0.01")
    assert 2 * w[2] > sum(
        k * (k - 1) * upper(w[k]) / R(2) ** (k - 2) for k in range(4, last) if w[k] < 0
    )
    assert sum(upper(w[k]) * 2 ** (last - k) for k in range(2, last)) < 99
    assert sum(
        k * (k - 1) * upper(w[k]) * 2 ** (last - k) for k in range(2, last)
    ) < 100 * last * (last - 1)
    assert sum(upper(w[k]) for k in range(2, last)) < 1
    c = (arb_poly(w) ** 2).coeffs()
    assert c[0] == 1 and sum(upper(c[k]) / R(4) ** k for k in range(1, len(c))) < 1
    g = [R(1)]
    for j in range(1, J):
        g.append(-sum(c[k] * g[j - k] for k in range(1, min(j + 1, len(c)))))
    return w


def initial(series, which):
    # This entire function just proposes a finite vector for verify().
    h, omega, y = series
    a = R(which).sqrt() / 10**5
    for _ in range(12):
        b = sum(h[k] * a**k for k in range(len(omega))) - H
        deriv = sum(k * h[k] * a ** (k - 1) for k in range(1, len(omega)))
        a = (a - b / deriv).mid()
    x = [R(0)] * n
    x[0] = sum(v * a**k for k, v in enumerate(omega))
    x[1] = a
    for k in range(N + 1):
        if k == 1:
            continue
        z = sum(y[j][j + k] * a**j for j in range(max(k, 1), len(y)))
        if k == 0:
            x[2] = z.real
        else:
            x[2 * k - 1], x[2 * k] = z.real, z.imag
    x = [v.mid() for v in x]
    for _ in range(2):
        resid, jac, *_ = data(x)
        delta = jac.solve(resid)
        x = [(x[k] - delta[k, 0]).mid() for k in range(n)]
    return x


def upper(z):
    return z.abs_upper()


def l1(items):
    return sum(map(upper, items), R(0))


def vector(col):
    return Matrix([[a] for a in col])


def at(x, j):
    if j < 0:
        return at(x, -j).conjugate()
    if j == 0:
        return C(x[2])
    if j == 1:
        return C(x[1])
    return C(x[2 * j - 1], x[2 * j])


def value(column):
    # g comes from the full polynomial w^2 in configure().
    Z = F([at(column, j) for j in range(-N, N + 1)])
    P = F([1])
    total = [C(0)] * (2 * N * J + 1)
    der = [C(0)] * (2 * N * (J - 1) + 1)
    for j in range(1, J + 1):
        P *= Z
        if j >= 2:
            q = -g[j - 1] / j
            kp = P * q
            for k in range(-j * N, j * N + 1):
                total[k] += kp[k + j * N]
        if j < J:
            kp = P * (-g[j])
            for k in range(-j * N, j * N + 1):
                der[k] += kp[k + j * N]
    return total, der


def symbol(omega, k):
    arg = (I * k * omega * H).exp()
    z = d + I * k * omega
    b = 1 + z * arg
    g = I * k * arg * (1 + H * z)
    if k == 1:
        return b, g
    return 1 / b, -g / (b * b)


def data(x):
    Y, D = value(x)
    w = x[0]
    table = [symbol(w, k) for k in range(N + 1)]

    def row(k, h):
        # Residual when h is None. Otherwise differentiate along real basis vector h.
        L, Lw = table[k]
        if h is None:
            return L * x[1] - Y[k] if k == 1 else at(x, k) - L * Y[k]
        if h == 0:
            return Lw * x[1] if k == 1 else -Lw * Y[k]
        if h == 1:
            dy = D[k - 1] + D[k + 1]
        elif h == 2:
            dy = D[k]
        elif h % 2:
            j = (h + 1) // 2
            dy = D[k - j] + D[k + j]
        else:
            j = h // 2
            dy = I * (D[k - j] - D[k + j])
        if k == 1:
            return L * (h == 1) - dy
        if k == 0:
            direct = C(int(h == 2))
        else:
            direct = C(int(h == 2 * k - 1), int(h == 2 * k))
        return direct - L * dy

    def column(h):
        y = [row(k, h) for k in range(N + 1)]
        assert y[0].imag.contains(0)
        return [y[1].real, y[1].imag, y[0].real] + [
            z for v in y[2:] for z in [v.real, v.imag]
        ]

    residual = vector(column(None))
    jac = Matrix([column(j) for j in range(n)]).transpose()
    return residual, jac, Y, D, table


def verify(x, order, which):
    assert all(t.is_finite() and t.is_exact() for t in x)
    root, invdata, Y, D, table = data(x)
    inv = invdata.inv()
    sizes = [l1(inv[i, k] for i in range(n)) for k in range(n)]
    K = max(map(upper, sizes))
    assert all(upper(s) <= K for s in sizes)
    assert K < 10**44
    high = R(1) / 2
    low = R(435) / 1000
    assert low < x[0] - r < x[0] + r < high
    assert d * d + 4 * low**2 > R(5) ** 2 / 16
    assert H < 7 and d < 1
    norm = l1(at(x, k) for k in range(-N, N + 1))
    assert norm + 2 * r < m
    assert x[1] - r > 0
    assert x[0] + r < 1
    # Analytic remainders for R and R', valid for all vectors in this ball.
    t = 4 * m
    errR = m * t**J / (1 - t)
    errD = t**J / (1 - t)
    R0 = 4 * m * m / (1 - t)
    R1 = t / (1 - t)
    R2 = 4 / (1 - t) ** 2
    # image defect bound in full l1 norm
    defect = inv * root
    finite = l1(defect[i, 0] for i in range(n)) + 5 * K * errR
    tail = 5 * (l1(Y[k] for k in range(-N * J, N * J + 1) if abs(k) > N) + errR)
    Y0 = finite + tail
    assert Y0 < r / 10, (Y0, finite, tail)
    # Effect of neglected input modes on low output rows at the center.
    spill = R(0)

    def rem(j):
        return (
            l1(D[k] for k in range(-N * (J - 1), N * (J - 1) + 1) if abs(k) >= j) + errD
        )

    for i, mag in enumerate(sizes):
        k = 1 if i <= 1 else 0 if i == 2 else (i + 1) // 2
        scale = R(1) if k == 1 else upper(table[k][0])
        spill += mag * 2 * scale * rem(N + 1 - k)
    # Derivative and second derivative estimates. The frequency is real.
    # L'_k = -D'_k/D_k^2, |D_k|>=|k|/8 for |k|>=2.
    assert 64 * ((1 + H * d) / 2 + H * high) < 500
    assert d + N * high < 10
    assert 64 * (2 * H + H * H * 10) + 1024 * (1 + H * 10) ** 2 / 2 < 3000000
    assert 1 + H * (d + high) < 11 and 2 * H + H * H * (d + high) < 90
    # The 1-mode product D_1(omega) a has two real coordinates.
    Hess = 2 * (90 * m + 22) + 3000000 * R0 + 2000 * R1 + 20 * R2
    assert Hess < 200
    Zfin = K * 10 * errD + spill + K * Hess * r
    Ztail = 500 * R0 + 10 * R1
    Z = Zfin + Ztail
    assert Z < R(1) / 10 and Y0 + Z * r < r, (Z, spill, Y0)
    v = (1 - d * d).sqrt()
    P = (-d).acos() / v
    assert (P - H) * (-1) ** order > 0
    assert abs(P - H) < R("1e-18")
    om = x[0] + R(0, r)
    amp = x[1] + R(0, r)
    period = 2 * R.pi() * d / om
    correction = l1(at(x, k) for k in range(-N, N + 1) if abs(k) != 1) + 2 * r
    assert R("0.435") < om < R("0.436") and abs(om - v) < R("1e-7")
    assert R("0.000009") < amp < R("0.000021")
    assert abs(amp**2 * 10**10 - which) < R("0.1")
    assert correction < R("1e-8")
    assert 2 * amp * R("0.01").sin() > correction and 2 * amp * R("0.01").cos() > 8 * R0
    assert om * H < R.pi() - R("0.02")
    assert M1_bound(R1, om)
    import floquet

    c1, c2 = floquet.test(d, H, om, D, errD + 2 * r * R2, R1, N)
    assert (-1) ** (order - which) * c1 > 0
    assert c1 * invdata.det() < 0
    det = invdata.det()
    assert (-1) ** (order - which) * det < 0
    print("orbit", which, "a", amp.str(24), "period", period.str(29))
    print("K", K.str(5), "Y", Y0.str(5), "incoming", spill.str(5), "Z", Z.str(8))
    print("det", det.str(12), "stable" if c1 > 0 else "unstable")
    return det


def M1_bound(R1, om):
    # Scalar hypotheses for the Floquet test in the proof.
    assert R1 < R("0.001") and 6 < H < R("6.2")
    DK = 1 + (d + I * om) * (I * om * H).exp()
    assert abs(DK) < R("0.00001")
    assert abs(1 + H * (d + I * om)) > 7
    return True


def run(order):
    w = configure(order)
    P = (-d).acos() / (1 - d * d).sqrt()
    print("m", order, "scaled delay gap", (H - P).str(14))
    series = jets(w, 27)
    for which in range(1, order + 1):
        x = initial(series, which)
        verify(x, order, which)


if __name__ == "__main__":
    for order in targets:
        run(order)
    print("All nine enclosures and determinant signs passed.")
```

### floquet.py

```python
"""Direct Floquet check in the Fourier algebra for the small solutions.
The linear solves only find centers. The bounds include the infinite tail,
the true orbit error, the frequency error and the nonlinear derivative tail.
"""

from flint import arb as R, acb as C, acb_mat, acb_poly as F

if not __debug__:
    raise RuntimeError("Enable assertions.")
I = C(0, 1)


def norm(y):
    return sum((z.abs_upper() for z in y), R(0))


def pad(x, err):
    return x + C(R(0, err), R(0, err))


def test(d, H, om, D, delta, bnd, N):
    assert d > R("0.8999") and d < R("0.9001")
    assert R("0.435") < om < R("0.436") and 6 < H < R("6.2")
    v = (1 - d * d).sqrt()
    assert abs(om - v) < R("1e-7") and abs(H - (-d).acos() / v) < R("1e-7")
    assert bnd < R("0.001") and 5 * bnd < R(1) / 2
    assert norm(D) + delta < R("0.001")
    assert len(D) % 2 == 1
    low = len(D) // 2
    assert low >= 2 * N
    poly = F([D[k] for k in range(-low, low + 1)])
    Q = [k for k in range(-N, N + 1) if abs(k) != 1]
    ALL = list(range(-N, N + 1))
    L = {}
    L1 = {}
    for k in Q + [1]:
        t = d + I * k * om
        phase = (I * k * om * H).exp()
        S = 1 + t * phase
        Sp = phase * (1 + H * t)
        if k == 1:
            S1 = S
            S1p = Sp
        else:
            L[k] = 1 / S
            L1[k] = -Sp / (S * S)
    assert abs(S1) < R("0.00001") and 7 < abs(S1p) < 8
    # Trial coefficients for both columns and their derivatives.
    M = acb_mat([[int(k == j) - L[k] * D[k - j] for j in Q] for k in Q])

    def conv(v):
        p = poly * F([v[k] for k in ALL])
        end = N + low
        return {k: p[end + k] for k in range(-end, end + 1)}

    def tail(z):
        return norm(v for k, v in z.items() if abs(k) > N)

    def extend(h, w):
        out = {1: h, -1: h.conjugate()}
        out.update((k, w[j, 0].mid()) for j, k in enumerate(Q))
        assert all(z.is_exact() and z.is_finite() for z in out.values())
        return out

    def column(h):
        rhs = acb_mat([[L[k] * (D[k - 1] * h + D[k + 1] * h.conjugate())] for k in Q])
        p = extend(h, M.solve(rhs))
        f = conv(p)
        q = extend(C(0), M.solve(acb_mat([[L1[k] * f[k]] for k in Q])))
        g = conv(q)
        rp = norm(p[k] - L[k] * f[k] for k in Q) + 5 * (
            tail(f) + delta * norm(p.values())
        )
        ep = 2 * rp
        fp = delta * norm(p.values()) + bnd * ep
        rq = (
            norm(q[k] - L1[k] * f[k] - L[k] * g[k] for k in Q)
            + 500 * (tail(f) + fp)
            + 5 * (tail(g) + delta * norm(q.values()))
        )
        eq = 2 * rq
        fq = delta * norm(q.values()) + bnd * eq
        return pad(S1 * h - f[1], fp), pad(S1p * h - g[1], fq)

    A, Ap = column(C(1))
    B, Bp = column(I)
    assert B.contains(0)
    # B=0 exactly by translation. Real determinant on the two resonant modes.
    c1 = (A.conjugate() * Bp).imag
    assert abs(A) < R("1e-6") and not c1.contains(0)
    assert abs(c1) < R("1e-6")
    # Cauchy bound for the lambda^2 coefficient of the second column:
    # sup <= .02 at radius .002, hence <=5000.
    c2 = (Ap.conjugate() * Bp).imag + R(0, 5000 * A.abs_upper())
    assert R("50.1") < c2 < R("50.9")
    assert 50000 * R("1e-7") / (1 - R("1e-7") / R("0.002")) < R("0.006")
    print("Floquet determinant c1", c1.str(9), "c2", c2.str(8))
    print("Second scaled exponent", (-c1 / (c2 + R(0, R("0.006")))).str(10))
    return c1, c2
```

### algebra.py

```python
"""Independent exact check of the Schwarzian, harmonic algebra and parameter slopes."""

from sympy import (
    symbols,
    I,
    rem,
    cancel,
    binomial,
    factorial,
    Rational as Q,
    diff,
    Function,
    atan,
    expand,
    series,
    simplify,
    re,
    im,
)

if not __debug__:
    raise RuntimeError("Enable assertions.")
u, d, v, b, e, P, p, q, h, r = symbols("u d v b e P p q h r", real=True)


def zero(x):
    assert simplify(x) == 0, x


def circle(x):
    num = expand(x.as_numer_denom()[0])
    for part in (re(num), im(num)):
        zero(rem(part, v**2 + d**2 - 1, v))


def schwarz(y):
    g = diff(y, u)
    return diff(g, u, 2) / g - Q(3, 2) * (diff(g, u) / g) ** 2


T = 20 * (atan(20 + Q(401, 20) * u) - atan(20))
B = (1 + u) ** 2 + u**2 / 400
zero(diff(T, u) - 1 / B)
zero(schwarz(T) + 1 / (200 * B**2))
zero(series(u - T, u, 0, 4).removeO() - u**2 + (1 - Q(1, 1200)) * u**3)
zero(schwarz(u - b * u**2 - e * u**3).subs(u, 0) + 6 * (e + b * b))
w = Function("w")(u)
g = w**-2
zero(diff(g, u, 2) / g - Q(3, 2) * (diff(g, u) / g) ** 2 + 2 * diff(w, u, 2) / w)
print("Schwarzian identities and cubic feedback checked.")

z = -d - I * v
circle(1 + (d + I * v) * (-d + I * v))
circle(
    I * p * (-d + I * v) + I * q * (d + I * v) * (-d + I * v) + v * p + I * (d * p + q)
)
C = 2 * b * b * (2 / (1 + d) + z**2 / (d + 2 * I * v + z**2)) + 3 * e
D = (1 + d) * (5 - 4 * d)
C0 = 3 * (e + b * b) + b * b * (1 - d) * (7 - 8 * d + 4 * I * v) / D
circle(C - C0)
circle(
    -I * v * (d + I * v) / (1 + P * (d + I * v))
    - (v * v - I * v * (P + d)) / (1 + 2 * d * P + P * P)
)
U = P + d
g = 7 - 8 * d - 4 * (1 - d * d) / U
der = diff(g, d) + diff(g, P) * (1 + d * P) / (1 - d * d)
circle(der + 8 - 4 * (3 * d * U + 2 * v * v) / U**2)
circle(2 * U * U - 3 * d * U - 2 * v * v - (2 * P * P + P * d + d * d - 2))
circle((U * re(C0) - v * im(C0)) - U * (3 * (e + b * b) + b * b * (1 - d) * g / D))
print(
    "Complex harmonic, crossing derivative, damping criterion and monotonicity checked."
)

for j in range(1, 14):
    zero(expand((1 + u) ** (2 * j + 1)).coeff(u, j) - binomial(2 * j + 1, j))
    # Coefficient in d/dh of -1/(w+h*u^(2j))^2, using w(0)=1.
    zero(
        cancel(diff(-((w + h * u ** (2 * j)) ** -2), h).subs(h, 0) / u ** (2 * j))
        - 2 / w**3
    )
    poly = 1
    for k in range(1, j + 1):
        poly *= u - k * r * r
    zero(poly.subs(u, 0) - (-1) ** j * factorial(j) * r ** (2 * j))
    for k in range(1, j + 1):
        zero(
            diff(poly, u).subs(u, k * r * r)
            - (-1) ** (j - k) * factorial(k - 1) * factorial(j - k) * r ** (2 * j - 2)
        )
print(
    "Triangular coefficient sensitivity and prescribed root directions checked through 13."
)
```

### verify.log

```text
Critical delay P [6.1725813712212865501915246670729492604850063041218999797, 6.1725813712212865501915246670729492604850063041218999798]
Damping-one critical delay [5.555323234099157895172372200365654334436505673, 5.555323234099157895172372200365654334436505674]
Detuning P-H [0.0000000012212865501915246670, 0.0000000012212865501915246671]
First harmonic coefficient -267/53200 + i*nu* 20/133
Squared first Fourier amplitude [0.0000000023823790031570, 0.0000000047647580063141]
Brouwer image contained strictly in the rectangle.
p [0.011169786350, 0.011858033553]
-q [0.075450160250, 0.076369582732]
Nonzero mode, positive shifted orbit, simple zeros and slow oscillation verified.
Direction threshold d* [0.851185565812210640715635758970, 0.851185565812210640715635758971]
All exact checks passed.
{"delay": "5555323233/1000000000", "critical_numerators": [5555323234099157895172372200365654334436505673, 5555323234099157895172372200365654334436505674], "denominator": 1000000000000000000000000000000000000000000000}
```

### orbit.log

```text
Maximum inverse column sum [1.524253469e+10 +/- 0.833]
Finite defect [4.336098174e-74 +/- 9.68e-85] tail defect [2.308579342e-58 +/- 3.86e-68]
Finite derivative bound [0.0002038105039 +/- 9.59e-15] of which incoming tail [0.0002038105023 +/- 1.76e-14]
Tail derivative bound [0.006063638183 +/- 9.03e-14] total [0.006267448687 +/- 2.00e-13]
Full l1 contraction proved with radius [1.0000e-24 +/- 3e-33]
Delay for unit damping [5.5553232330000000000 +/- 3e-24] versus first crossing [5.555323234099157895172 +/- 3.73e-22]
Scaled angular frequency [0.43588989439576943599275 +/- 2.78e-24]
First positive Fourier coefficient [6.018211560624856050e-5 +/- 5.93e-24]
Floquet determinant c1 [-4.64088882e-10 +/- 1.51e-19] c2 [50.21141 +/- 5.87e-6]
Second scaled exponent [9.24e-12 +/- 3.81e-15]
Period for unit damping [12.9731541133808666432009 +/- 5.59e-23]
Bound on the higher and constant correction [7.034748376379448e-9 +/- 3.59e-25]
All rigorous interval checks passed.
```

### cycles.log

```text
m 2 scaled delay gap [-2.0000000000000e-20 +/- 3e-38]
Floquet determinant c1 [-3.79994342e-21 +/- 7.78e-31] c2 [50.211407 +/- 2.99e-7]
Second scaled exponent [7.57e-23 +/- 3.02e-26]
orbit 1 a [1.00000186118093277333942e-5 +/- 2.95e-29] period [12.973154114649606404190275598 +/- 2.09e-28]
K [1.8613e+21 +/- 9.41e+15] Y [9.4515e-81 +/- 3.95e-86] incoming [2.0202e-5 +/- 9.23e-11] Z [0.0081066713 +/- 3.25e-11]
det [3.79995049326e-26 +/- 3.63e-38] unstable
Floquet determinant c1 [7.59977368e-21 +/- 5.1e-32] c2 [50.211407 +/- 3.45e-7]
Second scaled exponent [-1.514e-22 +/- 6.26e-26]
orbit 2 a [1.41420303420835199483316e-5 +/- 8.69e-30] period [12.973154114677188764655007007 +/- 2.67e-28]
K [9.3067e+20 +/- 1.02e+15] Y [3.4213e-78 +/- 3.28e-83] incoming [2.8570e-5 +/- 1.47e-10] Z [0.0081150393 +/- 2.16e-11]
det [-1.07476230070e-25 +/- 3.49e-37] stable
m 3 scaled delay gap [6.0000000000000e-30 +/- 1.24e-46]
Floquet determinant c1 [7.60023764e-31 +/- 2.80e-40] c2 [50.211407 +/- 2.99e-7]
Second scaled exponent [-1.514e-32 +/- 5.34e-36]
orbit 1 a [9.99997394255207427500432e-6 +/- 3.38e-30] period [12.973154114649606157802086696 +/- 8.35e-29]
K [9.3060e+30 +/- 2.35e+25] Y [4.7235e-78 +/- 4.01e-83] incoming [2.0202e-5 +/- 2.04e-12] Z [0.0081066712 +/- 2.27e-11]
det [-7.60021784181e-36 +/- 3.73e-48] stable
Floquet determinant c1 [-7.59809752e-31 +/- 4.06e-40] c2 [50.211407 +/- 3.45e-7]
Second scaled exponent [1.513e-32 +/- 4.03e-36]
orbit 2 a [1.41427254370784972649170e-5 +/- 3.10e-30] period [12.973154114677194187728769726 +/- 6.89e-29]
K [9.3088e+30 +/- 3.68e+25] Y [5.0744e-78 +/- 4.01e-83] incoming [2.8572e-5 +/- 4.50e-10] Z [0.0081150407 +/- 2.59e-11]
det [1.07457807220e-35 +/- 2.10e-47] unstable
Floquet determinant c1 [2.27807510e-30 +/- 2.42e-39] c2 [50.211407 +/- 3.91e-7]
Second scaled exponent [-4.537e-32 +/- 5.75e-36]
orbit 3 a [1.73192893273913644273034e-5 +/- 3.04e-29] period [12.973154114704761225689491899 +/- 1.89e-28]
K [3.1048e+30 +/- 4.11e+24] Y [1.2559e-77 +/- 4.70e-82] incoming [3.4989e-5 +/- 2.58e-10] Z [0.0081214584 +/- 3.24e-11]
det [-3.94546417760e-35 +/- 1.10e-47] stable
m 4 scaled delay gap [-2.4000001219000e-39 +/- 2.03e-53]
Floquet determinant c1 [-2.27941569e-40 +/- 4.59e-49] c2 [50.211407 +/- 2.99e-7]
Second scaled exponent [4.540e-42 +/- 9.06e-46]
orbit 1 a [1.00002313202375721904929e-5 +/- 3.79e-29] period [12.973154114649607577681044522 +/- 3.91e-28]
K [3.1029e+40 +/- 1.8e+32] Y [1.5746e-68 +/- 1.70e-73] incoming [2.0203e-5 +/- 4.79e-10] Z [0.0081066721 +/- 1.10e-11]
det [2.27946841406e-45 +/- 3.97e-57] unstable
Floquet determinant c1 [1.52457576e-40 +/- 6.99e-50] c2 [50.211407 +/- 3.45e-7]
Second scaled exponent [-3.036e-42 +/- 6.77e-46]
orbit 2 a [1.41375384942525859516588e-5 +/- 4.64e-29] period [12.973154114677153726329458447 +/- 4.72e-28]
K [4.6393e+40 +/- 4.95e+35] Y [2.3543e-68 +/- 3.71e-73] incoming [2.8561e-5 +/- 7.13e-11] Z [0.0081150308 +/- 3.24e-11]
det [-2.15537485055e-45 +/- 4.99e-57] stable
Floquet determinant c1 [-2.27898011e-40 +/- 4.18e-49] c2 [50.211407 +/- 3.91e-7]
Second scaled exponent [4.539e-42 +/- 7.73e-46]
orbit 3 a [1.73388680962747756149588e-5 +/- 2.45e-29] period [12.973154114704948395943108649 +/- 1.77e-28]
K [3.1036e+40 +/- 3.69e+35] Y [1.5750e-68 +/- 4.66e-73] incoming [3.5029e-5 +/- 1.88e-10] Z [0.0081214984 +/- 2.00e-11]
det [3.95149355034e-45 +/- 2.79e-57] unstable
Floquet determinant c1 [8.93396350e-40 +/- 3.37e-49] c2 [50.211407 +/- 4.36e-7]
Second scaled exponent [-1.779e-41 +/- 4.83e-45]
orbit 4 a [1.99817340094900453407444e-5 +/- 1.95e-29] period [12.973154114732154712708929177 +/- 1.59e-28]
K [7.9170e+39 +/- 3.09e+33] Y [4.0176e-69 +/- 8.46e-75] incoming [4.0368e-5 +/- 3.64e-10] Z [0.0081268376 +/- 3.86e-11]
det [-1.78516082553e-44 +/- 4.15e-56] stable
All nine enclosures and determinant signs passed.
```

### algebra.log

```text
Schwarzian identities and cubic feedback checked.
Complex harmonic, crossing derivative, damping criterion and monotonicity checked.
Triangular coefficient sensitivity and prescribed root directions checked through 13.
```
