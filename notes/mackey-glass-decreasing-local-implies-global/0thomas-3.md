# The exact delay threshold for decreasing Mackey–Glass feedback at every positive exponent

**0thomas with OpenAI Codex · 13 December 2026.** A proposed computer-assisted proof extending [candidate 5876](https://github.com/0thomas/left-to-solve-biology/tree/faee6a15d5a7c946b27ab39f4b0d28222e123b18/evidence/mackey-glass-decreasing-local-implies-global/0thomas-1). This supplemental result is offered for mathematical review.

## 1. Statement

Consider continuous nonnegative histories for the scalar equation

$$
 x'(t)=-x(t)+\frac{2}{1+x(t-h)^n},\qquad h\ge0.
$$

For **each real $n>2$** let $a=n/2$. Every solution tends to $1$ if and only if

$$
 0\le h\le h_*=\frac{\arccos(-1/a)}{\sqrt{a^2-1}} .
$$

Attraction is uniform over this closed delay interval and any bounded family of histories for the fixed exponent. The equilibrium is also Lyapunov stable, including at the first imaginary-root crossing. For each fixed larger delay, a dense countable intersection of open subsets of the nonnegative history space consists of histories that do not converge to the equilibrium.

For **$0<n\le2$** the equilibrium attracts every solution at every finite delay. For $n=20$ the sharp threshold is $\arccos(-1/10)/\sqrt{99}\approx0.167938175462350165$.

**Proof strategy.** A frequency inequality at the critical delay has a stationary zero at the critical frequency. To turn its non-strict sign into global convergence, we shift the feedback by a delay-dependent amount and control the derivative of the nonlinear remainder by a pointwise inequality. The derivative estimate is what permits exponents arbitrarily close to two. The proof uses two finite interval calculations. Both are given with a separate reproducibility check.

## 2. Bounded complete solutions

Write $f_n(x)=2/(1+x^n)$. Variation of constants and the method of steps give global solutions with $0\le x(t)\le 2+x(0)e^{-t}$, strictly positive for $t>0$. Zero delay follows directly by scalar ODE comparison. For $n<1$ the vector field at zero points strictly right and is strictly decreasing, so uniqueness is unaffected by the unbounded derivative there.

To obtain uniform attraction on any compact delay interval it suffices to show that **every bounded complete nonnegative solution is constant**. Indeed, a failure of uniform attraction gives bounded histories, a converging subsequence of delays and times tending to infinity with $|x(t)-1|$ bounded below by a positive constant. Translating by those times, we obtain uniformly bounded and equicontinuous functions on each compact interval for sufficiently late times. Diagonal extraction gives local uniform convergence. The integral equation passes to the limit even with varying shifts, giving a bounded complete solution with $x(0)\ne1$. Uniform attraction of individual values gives uniform attraction in the segment supremum norm since the delays are bounded. Lyapunov stability on the same delay interval follows by combining this result on a fixed bounded neighborhood with finite-time continuous dependence. For the latter, until the solution exits $[1/2,3/2]$, Grönwall bounds the running distance to $1$ by the initial distance times $\exp((1+\operatorname{Lip}(f_n))t)$ using the Lipschitz constant there.

For a bounded complete solution let $m=\inf x$ and $M=\sup x$. Integrating from $-\infty$ gives $m\ge f_n(M)$ and $M\le f_n(m)$, whence $m\le1\le M$. If $0<n\le2$, it follows that $m\ge f_2(M)$ and $M\le f_2(m)$, so $m\ge f_2(f_2(m))$. But

$$
 f_2(f_2(m))-m=\frac{(1-m)^3(m^2+m+2)}{(1+m^2)^2+4}.
$$

Thus $m=1=M$, proving the small-exponent assertion.

For the rest assume $n>2$ and put

$$
 d=1/a,\quad q=\sqrt{1-d^2},\quad
 \phi=\arccos(-d),\quad\psi=\pi-\phi,\quad P=\phi/q,\quad H=ah .
$$

Here $0<d<1$ and $h\le h_*$ is equivalent to $H\le P$. Scale time and state by $z(s)=a(x(s/a)-1)$, and define

$$
 T(u)=\frac{(1+du)^{2/d}-1}{(1+du)^{2/d}+1}
     =\tanh\!\left(\frac{\log(1+du)}d\right),\qquad R(u)=u-T(u).
$$

Use the continuous extension $T(-1/d)=-1$. We have

$$
 z'(s)+d z(s)=-T(z(s-H)),\quad uT(u)\ge0,\quad |T|\le1,\quad T'(0)=1.
$$

For $H\le P$ and a bounded complete trajectory, any $z(t)\ne0$ has a last zero $s<t$. A constant strict sign throughout its past would contradict $z(t)=-\int_{-\infty}^t e^{-d(t-r)}T(z(r-H))\,dr$.
Over the first delay after $s$, use $|T|\le1$. From $s+H$ until the next zero the forcing opposes the sign. Thus

$$
 |z(t)|\le \frac{1-e^{-dH}}{d}\le
 \min\left(\frac1d,\frac{P}{1+dP/2}\right)\le \frac85 . \tag{1}
$$

The middle inequality follows from $(1+u/2)e^{-u}\ge1-u/2$ for $u\ge0$, by differentiation. For $d\ge5/8$ the last estimate follows from $1/d$, and otherwise it is checked on the parameter intervals in Section 4. In particular $H=0$ is included.

## 3. The two estimates and why they suffice

Define a shift increment $A=\psi/q$, the actual shift $\theta=H+A$, and two operators

$$
 \mathcal B_H v(t)=v(t)+d\,v(t+H)+v'(t+H),\qquad (Sv)(t)=v(t-\theta).
$$

On modes $e^{i\omega t}$ the symbol of the first operator is $B=1+(d+i\omega)e^{i\omega H}$. The shifted equation for a complete trajectory reads $\mathcal B_H z=R(z)$. Set

$$
 \kappa=\frac1{P+d},\qquad \alpha=\frac{3d}{2},\qquad K(\omega)=\frac43+\frac38\omega^2 .
$$

We use the following two inequalities.

**Frequency estimate.** For $0\le H\le P$ and real $\omega$,

$$
 Q=K(\omega)|B|^2-\operatorname{Re}B+\kappa\omega\operatorname{Im}B
   -\alpha(1+\cos(\omega\theta))|1-B|^2\ \ge 0 . \tag{2}
$$

**Nonlinear estimate.** For $|u|\le\min(1/d,8/5)$, write $t=T(u)$ and $g=R'(u)$. Then

$$
 \begin{aligned}
 uR(u)-\frac43 R(u)^2
  -\frac38\left(\frac54g^4+\frac15t^4-d^2u^2g^2\right)
 \ \ge\ \frac d2t^3+\left(\frac{3d}{16}+\frac1{100}\right)t^4 .
 \end{aligned} \tag{3}
$$

Sections 4–6 establish these estimates. We first prove the implication for complete trajectories so that the roles of the terms are explicit.

**Cutoff.** Fix a bounded complete solution and take $L$ large. Put $v(t)=\chi(|t|-L)z(t)$, where $\chi=1$ on $(-\infty,0]$, $\chi=0$ on $[1,\infty)$ and $\chi(s)=1-3s^2+2s^3$ on $[0,1]$. This compactly supported function belongs to $H^2(\mathbb R)$ since the first derivatives match and $z$ is twice continuously differentiable by the equation. It still obeys (1). Write

$$
 D_L=\sup_{\left||t|-L\right|\le 4(1+P+\pi/q)}|z(t)|,\quad
 f=T(v),\quad e=\mathcal B_H v-R(v).
$$

The error $e$ and its weak derivative vanish off $[-L-1-H,-L]\cup[L-H,L+1]$ up to endpoints. On these strips they are $O(D_L)$, as are $v,v'$ and $v''$ there almost everywhere. Indeed the equation bounds $z'$ in terms of values of $z$ at distances up to $H$, and its derivative bounds $z''$ using distances up to $2H$. The functions $T,R$ vanish at zero and have bounded derivatives on the state interval. The strip width and the derivative bounds on the cutoff are independent of $L$. The chosen neighborhood also covers the shifted values $f(t\pm\theta)$ on these strips, since $\theta\le\pi/q$. Constants may depend on the fixed exponent.

**Integrated frequency estimate.** Integrate (2) against $|\widehat v|^2$ with unitary Fourier normalization. The mixed sign follows from $\operatorname{Re}(B\overline{i\omega})=\omega\operatorname{Im}B$. With $2(1+\cos(\omega\theta))=|1+e^{-i\omega\theta}|^2$, Plancherel gives

$$
 \begin{aligned}
 0\le{}&
 \frac43\|\mathcal B_H v\|_2^2+\frac38\|(\mathcal B_H v)'\|_2^2-\int v\mathcal B_Hv\\
 &+\kappa\int v'\mathcal B_Hv
 -\frac{\alpha}{2}\|(I+S)(v-\mathcal B_Hv)\|_2^2 .
 \end{aligned}
$$

Replace $\mathcal B_Hv$ by $R(v)$, its derivative by $R'(v)v'$ and $v-\mathcal B_Hv$ by $f$. All errors cost $O(D_L^2)$ by the preceding support bounds, including the products involving $f$ shifted by $\theta$. Since $\int v'R(v)=0$ by a primitive and compact support, writing $g=R'(v)$ and $N=\|f+Sf\|_2$ yields

$$
 \int\left(vR(v)-\frac43 R(v)^2-\frac38 g^2(v')^2\right)
   +\frac{\alpha}{2}N^2\le C D_L^2 . \tag{4}
$$

**Derivative cost.** The identity $\int g^2 v v'=0$ follows by a primitive because $g$ is a function of $v$. Also $v'+dv=-f(t-H)+e(t-H)$ by the definition of $e$. It follows that

$$
 \begin{aligned}
 \int g^2(v')^2
 &=\int g^2\big((v'+dv)^2-d^2v^2\big)\\
 &\le\int\left(\frac54g^4+\frac15 f^4-d^2 v^2g^2\right)+C D_L^2 .
 \end{aligned} \tag{5}
$$

Here we used $g(t)^2 f(t-H)^2\le 5g(t)^4/4+f(t-H)^4/5$, translated the integral of the fourth power, and used the boundedness of $g$ and the error strips. The factor $\omega^2$ in $K$ strengthens (2) at high frequencies. Formula (5) pays for it using only pointwise functions of the state.

**Strict fourth-power estimate.** Put $I_4=\int f^4$. Combining (3)–(5) gives

$$
 \frac d2\int f^3+\left(\frac{3d}{16}+\frac1{100}\right)I_4+
 \frac{3d}{4}N^2\le C D_L^2 .
$$

By translating one copy of the cubic integral and using Cauchy–Schwarz,

$$
 2\left|\int f^3\right|
 =\left|\int(f+Sf)(f^2-f\,Sf+(Sf)^2)\right|\le3N\sqrt{I_4}.
$$

Completing a square yields

$$
 \frac1{100}I_4+\frac{3d}{4}
 \left(N-\frac{\sqrt{I_4}}2\right)^2\le C D_L^2 . \tag{6}
$$

First $D_L$ is bounded, so $T(z)\in L^4(\mathbb R)$ and hence $z\in L^4$ because $T(u)/u$ extends continuously at zero with value one and is positive on the compact state interval. Boundedness of $z'$ now forces $z$ to tend to zero at both ends of the line. Otherwise there would be disjoint intervals of a fixed positive length on which $|z|$ is bounded below. Thus $D_L\to0$, and applying (6) again forces $z\equiv0$. Section 2 proves the assertions through equality, subject to (2) and (3).

## 4. Frequency estimate near the critical pair

By evenness use $\omega\ge0$. Define

$$
 \lambda=\phi+dq,\quad \kappa=q/\lambda,\quad
 p=q^2/\lambda,\quad s=\omega/q,\quad M=d^2+\omega^2,\quad k=2K-1 .
$$

Set

$$
 \begin{aligned}
 C&=K-1+(K-\alpha)M,\\
 U&=kd+pqs^2,\qquad V=(kq-pd)s,\\
 Z&=U+iV-\alpha M e^{i\psi s}.
 \end{aligned}
$$

Then $U+iV=(k-i\kappa\omega)(d+i\omega)$, and expansion gives $Q=C+\operatorname{Re}(Ze^{i\omega H})$. We have $C>0$. This is immediate when $K\ge\alpha$. Otherwise $K-\alpha\ge-1/6$ and $\omega^2<4/9$, so $C\ge1/3-13/54>0$.

**Parameter and switch.** Use the half-angle parameter $\rho=\tan(\psi/2)$ and set

$$
 d=\frac{1-\rho^2}{1+\rho^2},\quad q=\frac{2\rho}{1+\rho^2},\quad
 c=\frac{3(1+\rho^4)}{4\pi\lambda(5/3+3q^2/4-\alpha)},\qquad W=1+cq^2 .
$$

The checker covers $[0,1]$ in $\rho$ by 384 equal closed intervals. The endpoints 0 and 1 are used only by continuity for these comparisons. In particular $A=\psi/q$ has limit one at $\rho=0$. The finite checks include $c>0$, $\kappa<2/3$, $W<6/5$ and $\phi c q<A$, whence $\phi W<\pi$ for $q>0$. If $d$ can be below $5/8$, the check $\phi/(q+d\phi/2)<8/5$ gives the bound in (1).

**Minimization in the delay.** For $0<s\le W$ it is enough to check

$$
 k-\kappa d-\alpha M A>0,\qquad
 Y(s)=U\sin(\phi s)+V\cos(\phi s)-\alpha M\sin(\pi s)>0 . \tag{7}
$$

Indeed $\operatorname{Im} Z\ge qs(k-\kappa d-\alpha M A)>0$, and $Y(s)=\operatorname{Im}(Ze^{i\phi s})$. The initial argument of $Z$ is in $(0,\pi)$. Adding $\phi s<\pi$ leaves an angle below $2\pi$ and with positive sine, so it remains below $\pi$. Consequently $Q$ is smallest at $H=P$. At $s=0$ it is independent of the delay. The function to bound below is

$$
 J(s)=C+U\cos(\phi s)-V\sin(\phi s)-\alpha M\cos(\pi s).
$$

**Checks at low frequencies.** The first inequality of (7) is verified throughout $[0,W]$. Write $\operatorname{sinc} y=\sin y/y$ with value one at zero. The remaining comparisons are as follows.

* On $[0,4/5]$, check $J>0$ and $Y/s>0$ using the continuous expression $\phi U\operatorname{sinc}(\phi s)+(kq-pd)\cos(\phi s)-\alpha M\pi\operatorname{sinc}(\pi s)$.
* On $[4/5,1]$ and $[1,W]$, check $Y'<0$ and $J''>0$. On $[1,W]$ also check $1/\lambda+cY'>0$.

At $s=1$, $Y(1)=p=q^2/\lambda$. Since $W-1=cq^2$, even the full possible drop from 1 to $W$ leaves $Y>0$ by the last comparison. Positivity to the left of 1 follows from $Y'<0$. This proves (7). At $H=P,\ \omega=q$ we have $B=0$, $\partial_\omega B=-q-i(d+P)$ and $\omega\theta=\pi$. Hence $J(1)=J'(1)=0$ directly from (2). Strict convexity on $[4/5,W]$ proves the remaining nonnegativity.

For clarity, with all primes now denoting $s$ derivatives the formulas checked are

$$
 \begin{aligned}
 Y'={}&(U'-\phi V)\sin(\phi s)+(V'+\phi U)\cos(\phi s)\\
      &-\alpha\big(M'\sin(\pi s)+\pi M\cos(\pi s)\big),\\
 J''={}&C''+(U''-2\phi V'-\phi^2U)\cos(\phi s)\\
      &-(V''+2\phi U'-\phi^2V)\sin(\phi s)\\
      &-\alpha\big((2q^2-\pi^2M)\cos(\pi s)-2\pi M'\sin(\pi s)\big).
 \end{aligned}
$$

## 5. Frequency estimate above the switch

For $s\ge W$ put $x=\omega-q\ge c q^3>0$. We prove $C>|Z|$, which suffices for every phase.

At $\omega\ge4$ use $R_0=\sqrt{M}\ge4$ and $|B|\in[R_0-1,R_0+1]$ in (2). Then

$$
 \frac{Q}{M}\ge K(1-1/R_0)^2-\frac1{R_0}-\frac1{R_0^2}-\kappa-2\alpha
 \ge \frac{22}{3}\frac9{16}-\frac14-\frac1{16}-\frac23-3>0 .
$$

This holds for every phase. It remains to check $c q^3\le x\le4$, allowing overlap.

**A nonsingular comparison.** Let $v=A x$, $\Delta=M-1=x(2q+x)$ and $z_0=x/(2q+x)$. Define

$$
 \begin{aligned}
 r_1 &= q\cos v+d\sin v-\frac{A^2 x}{2}\operatorname{sinc}^2(v/2),\\
 j_1 &= d\cos v-A(1+qx)\operatorname{sinc} v .
 \end{aligned}
$$

Then $e_0=(d+i\omega)e^{-i A\omega}=1+x(r_1+ij_1)$, since $e^{-i A q}=d-iq$. Rotation gives $|Z|=|(k-i\kappa\omega)e_0-\alpha M|$. Expanding and using $|e_0|^2=M$ gives

$$
 \begin{aligned}
 \frac{C^2-|Z|^2}{M}
 ={}&\Delta\left(K^2-2K\alpha-\frac{(K-1)^2}{M}\right)-\kappa^2\omega^2\\
    &+2\alpha\big(k(\operatorname{Re} e_0-1)+\kappa\omega\operatorname{Im}e_0\big).
 \end{aligned}
$$

Use $2(\operatorname{Re} e_0-1)=\Delta-|e_0-1|^2$ and $2\omega/(2q+x)=1+z_0$. Dividing by $\Delta$ reduces the check to positivity of

$$
 \begin{aligned}
 \frac{C^2-|Z|^2}{M\Delta}
 ={}& k-\alpha+(K-1)^2\frac{\Delta}{1+\Delta}
       -\alpha k z_0(r_1^2+j_1^2)\\
    &+\alpha\kappa(1+z_0)j_1-\kappa^2
       -\frac{q^4}{\lambda^2\Delta}.
 \end{aligned} \tag{8}
$$

The form (8) remains bounded as $q\to0$. Use $0\le z_0\le1$ and

$$
 \frac{q^4}{\Delta}\le \frac1{2c}
$$

since $\Delta\ge2c q^4$. Whenever the interval lower bound on $\Delta$ is positive, also compute the direct upper bound and take the smaller one. The checker bisects $[0,4]$ in $x$, intersecting with the necessary condition $x\ge c q^3$ using the lower endpoint of its enclosure. Each cell is proved empty or gives a strictly positive lower bound in (8). This finishes (2).

## 6. The pointwise nonlinear inequality

Let $t=T(u)$ and $g=R'(u)$. The positive extreme of $t$ is below $93/100$, since $\log(1+du)/d\le u$ for $u\ge0$ and $\tanh(8/5)<93/100$. The latter follows from $e^{16/5}<193/7$ by summing through degree 16 and bounding the tail by its first term divided by $1-(16/5)/18$. The negative extreme $-1$ is allowed. Split $[0,1]$ in the parameter $d$ into 128 equal closed intervals.

**Near the origin, $-4/5\le t\le93/100$.** Write the inverse as

$$
 u=U(t)=\frac{((1+t)/(1-t))^{d/2}-1}{d},\qquad (1-t^2)U'=1+dU.
$$

It is analytic for $|t|<1$ and has expansion $U=\sum_{j\ge0}b_j t^j$ with

$$
 b_0=0,\quad b_1=1,\quad b_{j+1}=\frac{d b_j+(j-1)b_{j-1}}{j+1},\qquad j\ge1.
$$

Induction gives $0\le b_j\le1$ and $b_2=d/2$. Define

$$
 V=\sum_{j\ge3}b_j t^{j-3},\quad
 W_0=d/2+tV,\quad A_0=1+tW_0,\quad
 G=\frac{d A_0+t}{1+dt A_0}.
$$

Then $R(u)=t^2 W_0$, $u=t A_0$ and $g=tG$ since $T'(u)=(1-t^2)/(1+du)$. Moreover $uR-(4/3)R^2=tR-R^2/3$. Subtract the cubic in (3) and divide by $t^4$, cancelling exactly at zero. The test is

$$
 V-\frac{W_0^2}3-\frac{3d}{16}
 -\frac38\left(\frac54G^4+\frac15-d^2A_0^2G^2\right)>\frac1{100}.
$$

The checker encloses $V$ by the terms through $b_{96}$ plus $t^{94}[-15,15]$ because $1/(1-|t|)\le100/7<15$. Each accepted cell has a positive interval lower bound for $1+dt A_0$. This proof treats $t=0$ by continuity, where (3) holds with equality.

**Negative tail, $-1\le t\le-4/5$.** Set $y=\sqrt{(1+t)/(1-t)}\in[0,1/3]$. Now

$$
 t=\frac{y^2-1}{y^2+1},\qquad
 u=\frac{y^d-1}d,\qquad
 g=1-\frac{4 y^{2-d}}{(1+y^2)^2}.
$$

These expressions include the endpoint $y=0$ for every $d>0$. The inverse $u$ increases with both $y$ and $d$. For $y>0$ the latter follows from $u=-\int_0^{-\log y}e^{-ds}\,ds$. Bound $u$ at opposite corners of the cell and intersect with $u\ge-8/5$. At the limiting parameter $d=0$ use $\log y\ge128(1-y^{-1/128})$ for $y>0$, from $e^a\ge1+a$. If the lower endpoint of $y$ is below $1/6$ in this first parameter cell, simply use $-8/5$. Since $0\le y\le1/3$, the power $y^{2-d}$ also increases with both arguments. All rational powers of endpoints are enclosed by integer comparisons as detailed in Section 8. The program checks (3) directly on these cells, using $tR-R^2/3$ for the first two terms. The two ranges prove (3) on the full band (1).

## 7. Every larger delay

We include the expanding cone argument of candidate 5876, valid here for every fixed $n>2$. Fix $d$ and $H>P$, and set $X=C([-H,0],\mathbb R)$, $U=\{v:\min v>-1/d\}$. Write $g=-T$ in this section. We use $U$ here for the open set of strictly positive histories in the original coordinates. The one-step map

$$
 (\mathcal{P}v)(s)=e^{-d(s+H)}v(0)+\int_{-H}^s e^{d(r-s)}g(v(r))\,dr
$$

maps $U$ into itself, is continuously Fréchet differentiable, and has compact derivative at zero $A_*=D\mathcal{P}(0)$ by the uniform $C^1$ bound on the image of the unit ball.

There is an expanding eigenvalue. Write $b(c)=\sqrt{e^{-2Hc}-(c+d)^2}$ for $c\ge0$ up to the unique zero of its radicand. The continuous function $Hb(c)+\arctan(b(c)/(c+d))$ starts at $Hq+\psi>\pi$ and ends at zero. At an interior point it equals $\pi$, so $\xi=c+i b(c)$ satisfies $\xi+d=-e^{-H\xi}$. Substitution gives the eigenvalue $e^{H\xi}$ of $A_*$ on the complex mode $e^{\xi s}$, of modulus greater than one.

Split $X=E\oplus Y$ by the compact-operator spectral projections onto eigenvalues of modulus greater than one and the remainder. Take conjugate pairs together, with any unit-modulus modes in $Y$. Choose $1<\beta<\gamma$ below the smallest expanding modulus. On $E,Y$ respectively take equivalent norms

$$
 \|u\|_E=\sup_{k\ge0}\gamma^k\|(A_*|_E)^{-k}u\|_\infty,\qquad
 \|v\|_Y=\sup_{k\ge0}\beta^{-k}\|A_*^kv\|_\infty .
$$

The spectral radius formula proves equivalence. In the maximum of these norms take a small closed ball $B_0\subset U$ about zero with $\operatorname{Lip}(\mathcal{P}-A_*)<\varepsilon<(\gamma-\beta)/2$. For a nonzero difference $u+v$ of points of this ball with $\|u\|_E\ge\|v\|_Y$, the image difference has $E$ part of size at least $(\gamma-\varepsilon)\|u\|_E$ and $Y$ part at most $(\beta+\varepsilon)\|u\|_E$. The cone is preserved with uniform expansion. Hence $K_0=\bigcap_{k\ge0}\mathcal{P}^{-k}B_0$ has no two distinct points whose difference lies in this cone.

For every $v\in U$, $D\mathcal{P}(v)$ has dense range. The continuous function $g'(v)$ is nowhere zero. Every $w\in C^1$ satisfying $w'(0)+d w(0)=g'(v(0))w(-H)$ is an output from the input $(w'+d w)/g'(v)$. Such $w$ are dense by polynomial approximation followed by adjusting the derivative at zero with a multiple of $s(1+s/H)^N$. Its derivative at zero is one, its endpoint values are zero, and its supremum tends to zero. Finite products of these derivatives still have dense range.

Each relatively closed $\mathcal{P}^{-k}K_0$ has empty interior in $U$. Otherwise some direction at an interior point would map by $D(\mathcal{P}^k)$ into the strict open cone, giving actual secants of $K_0$ inside the forbidden cone by differentiability. Every history converging to the equilibrium eventually stays in $B_0$, so it belongs to $\bigcup_k \mathcal{P}^{-k}K_0$. Baire's theorem gives the dense countable intersection claimed in Section 1, since $U$ itself is open and dense in the nonnegative history space in these coordinates.

## 8. Reproduction and error analysis

Run `python3 -I all_exponents.py` with assertions enabled. It uses only the Python standard library. The checker verifies the finite inequalities in Sections 4–6. The analytical deductions require independent mathematical review.

* **Intervals.** A pair of integers represents closed endpoints in units of $\epsilon_0=10^{-12}$. Products and quotients round outwards by integer floor and ceiling. All interval divisors are positive. Exact rational cut points use fractions.
* **Angles.** Use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$. For $0\le x<1/2$ use monotonicity and the alternating sums with 16 and 17 terms as lower and upper bounds. Compute $\psi=2\arctan\rho$ when the cell lies below $1/2$, and otherwise $\psi=\pi/2-2\arctan((1-\rho)/(1+\rho))$. For the first range use $A=(1+\rho^2)\arctan(\rho)/\rho$, enclosing the quotient by $1-\rho^2/3+\rho^4/5-\rho^6/7+[0,\rho^8/9]$. In the second range divide by the positive $q$.
* **Sine and cosine.** Take the downward-rounded midpoint, subtract an integer multiple of $\pi/2$ and check the reduced argument lies in $[-1,1]$. Evaluate sine through degree 17 and cosine through degree 16 by interval Horner arithmetic. The first omitted terms have absolute value at most $1/18!<\epsilon_0$. Enlarge by one unit and the larger half-width on both sides by the Lipschitz bound, and rotate the pair by the exact quadrant. For nonnegative arguments near zero use $1-x^2/6\le\operatorname{sinc}x\le1-x^2/6+x^4/120$ on $[0,1]$. Away from zero one can use direct division, with $[-1,1]$ as a fallback enclosure.
* **Rational powers.** For $x=a/b\in[0,1]$ and $h=m/n>0$, find the largest integer $j$ such that $j^n b^m\le10^{12n}a^m$. Both this inequality and its failure at $j+1$ are checked. The interval from $j\epsilon_0$ to $(j+1)\epsilon_0$ encloses $x^h$.
* **Coverage.** A cell where a comparison is undecided is split into two closed halves, and both must pass. Exceeding a subdivision depth limit aborts. The upper endpoint used for $W$ covers all switch points in each parameter cell. On the high side the lower endpoint of $c q^3$ includes every required $x$. An exclusion is allowed only when the interval is proved empty for the required range.

The production calculation gave the following counts.

| Test | Final intervals |
|---|---:|
| $s\in[0,4/5]$ | 9,090 |
| $s\in[4/5,1]$ | 1,718 |
| $s\in[1,W]$ | 453 |
| Higher frequencies, including exclusions below the switch | 50,122 |
| Nonlinear inverse series | 3,749 |
| Negative tail verified directly | 1,077 |
| Negative tail excluded by $u\ge-8/5$ | 66 |

**Separate audit.** The accompanying `audit_all.py` uses SymPy and python-flint 0.9.0. It uses a different parameterization by $\psi$, an altered switch factor $0.74$ in place of $3/4$, formal derivatives of series of Arb balls and a separate rearrangement of the determinant near the critical frequency. It expands $(1+du)^{2/d}$ directly for $|u|\le1/2$. Its coefficients $c_j$ satisfy $c_0=1$, $c_{j+1}=c_j(2-jd)/(j+1)$ and $|c_j|\le2$, so the tail after degree 48 lies in $u^{49}[-4,4]$. Elsewhere the audit uses monotone endpoint evaluation since $T$ increases with $u$ and decreases with $d$ on its domain. The latter follows from $\log(1+du)/d=\int_0^u (1+ds)^{-1}\,ds$. The audit passed with 52,974 frequency boxes and 12,657 state boxes, counting domain exclusions. Symbolic expansion verified both determinant forms, the mixed and derivative costs, the static algebra and the completed square.

**Origins and scope.** The question comes from [Liz and Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf). This builds on the frequency multiplier of [jaykobdetar, PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93), the shift and cutoff of [woud420, candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e), our [candidate 5876](https://github.com/0thomas/left-to-solve-biology/commit/faee6a15d5a7c946b27ab39f4b0d28222e123b18), [note 6023](https://github.com/0thomas/left-to-solve-biology/blob/e54645c3f930d12634a7206b5f8cf5062cca261d/notes/mackey-glass-decreasing-local-implies-global/0thomas-1.md) and [note 6059](https://github.com/0thomas/left-to-solve-biology/blob/19cac571fd8a8cf54db3407781fbc5304a9897f1/notes/mackey-glass-decreasing-local-implies-global/0thomas-2.md). Note 5970 by jswiergo provided a numerical check of the original instance. Here the derivative term in (2), its estimate (5) and the uniform treatment of the nearly singular frequency comparison extend the earlier argument to every positive real exponent. All claims concern the scalar equation with numerator two. Other feedback functions in the general conjecture remain outside the scope of this argument.

## Reproduction files

Save the two fenced programs under the indicated names. The second program is optional. They share no code. The hashes include a newline at the end of each Python file.

### all_exponents.py

SHA-256 `34b4f2d3bdd19086e0e2fbf0dafeb1389dfce7f7bc4892aca59d3bf5a78a06b6`

```python
"""Computer-assisted Mackey--Glass inequalities for all real n > 2, numerator 2.
Supplement to biology candidate 5876 by 0thomas, with OpenAI Codex.
Python 3 standard library only. Integer interval endpoints in units of 10^-12.
"""

from fractions import Fraction as F
from math import isqrt, factorial
from collections import Counter
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate.")
B = 10**12


def up(a, b):
    return -((-a) // b)


class Box:
    """Closed interval [lo/B, hi/B], with directed integer rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, a, b):
        assert a <= b
        self.lo, self.hi = a, b

    def __repr__(self):
        return f"[{self.lo},{self.hi}]/{B}"

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, v):
        if type(v) is int:
            return Box(self.lo + v * B, self.hi + v * B)
        return Box(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        if type(v) is int:
            if v < 0:
                return (-self) * (-v)
            return Box(self.lo * v, self.hi * v)
        x, y, a, b = self.lo, self.hi, v.lo, v.hi
        p, q, r, s = x * a, x * b, y * a, y * b
        return Box(min(p, q, r, s) // B, up(max(p, q, r, s), B))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if type(v) is int:
            assert v > 0
            return Box(self.lo // v, up(self.hi, v))
        assert v.lo > 0
        return self * Box(B * B // v.hi, up(B * B, v.lo))

    def __rtruediv__(self, u):
        return I(u) / self

    def sq(self):
        x, y = self.lo, self.hi
        return Box(
            0 if x <= 0 <= y else min(x * x, y * y) // B, up(max(x * x, y * y), B)
        )

    def sqrt(self):
        assert self.lo >= 0
        return Box(isqrt(B * self.lo), isqrt(B * self.hi) + 1)

    def pad(self, e):
        assert e >= 0
        return Box(self.lo - e, self.hi + e)


def I(a, b=None):
    if b is None:
        b = a
    return Box((a * B) // 1, -((-b * B) // 1))


def atan(x):
    assert 0 <= x.lo <= x.hi < B // 2

    def lower(v):
        return sum((-1) ** k * v ** (2 * k + 1) / (2 * k + 1) for k in range(16))

    l, h = F(x.lo, B), F(x.hi, B)
    return I(lower(l), lower(h) + h**33 / 33)


pi = 16 * atan(I(F(1, 5))) - 4 * atan(I(F(1, 239)))
assert 314159 * B // 100000 < pi.lo < pi.hi < 314160 * B // 100000


def sincos(x):
    # Evaluate at the midpoint, reduced by k*pi/2. Enlarge by the radius
    # because both functions are 1-Lipschitz.
    mid = (x.lo + x.hi) // 2
    k = (4 * mid + pi.lo) // (2 * pi.lo)
    r = Box(mid, mid) - k * pi / 2
    assert -B <= r.lo <= r.hi <= B and factorial(18) > B
    z = -r.sq()
    s = c = I(1)
    for i in range(8, 0, -1):
        s = 1 + z * s / ((2 * i) * (2 * i + 1))
        c = 1 + z * c / ((2 * i - 1) * (2 * i))
    err = 1 + x.hi - mid
    s, c = (r * s).pad(err), c.pad(err)
    return ((s, c), (c, -s), (-s, -c), (-c, s))[k % 4]


def sinc(x):
    """Enclose sin(x)/x, including the continuous value at zero."""
    assert x.lo >= 0
    if x.lo >= B // 3:
        return sincos(x)[0] / x
    if x.hi <= B:
        # 1 - x^2/6 + x^4/120 - ...
        y = x.sq()
        return Box((1 - y / 6).lo, (1 - y / 6 + y.sq() / 120).hi)
    return I(-1, 1)


class Band:
    """One closed interval of the half-angle parameter v=tan(psi/2)."""

    def __init__(self, l, r):
        v = I(l, r)
        D = 1 + v.sq()
        self.d = d = (1 - v.sq()) / D
        self.q = q = 2 * v / D
        self.Q = Q = q.sq()
        assert 0 <= d.lo <= d.hi <= B and q.lo >= 0
        if v.hi < B // 2:
            psi = 2 * atan(v)
            A = D * (
                1
                - v.sq() / 3
                + v.sq().sq() / 5
                - v.sq().sq() * v.sq() / 7
                + I(0, 1) * v.sq().sq().sq() / 9
            )
        else:
            psi = pi / 2 - 2 * atan((1 - v) / (1 + v))
            A = psi / q
        self.psi = psi
        self.phi = phi = pi - psi
        self.L = L = phi + d * q
        self.p = p = Q / L
        self.t = t = q / L
        self.a = a = 3 * d / 2
        # A=psi/q, including the continuous value at q=0.
        self.A = A
        self.c = c = 3 * (1 + v.sq().sq()) / (4 * pi * L * (I(5) / 3 + 3 * Q / 4 - a))
        assert c.lo > 0
        self.W = W = 1 + c * Q
        assert (phi * c * q).hi < self.A.lo
        assert t.hi * 3 < 2 * B
        if d.lo * 8 < 5 * B:
            assert (phi / (q + d * phi / 2)).hi * 5 < 8 * B
        assert a.hi * 2 <= 3 * B
        assert W.hi * 5 < 6 * B
        assert (I(5) / 3 + 3 * Q * W.sq() / 4 - a).lo > 0

    def low(self, s, part):
        # s = frequency/q. Require Im Z > 0 away from s=0.
        # Check Y/s and J near the origin. On either side of one check
        # Y' < 0 and J'' > 0. To its right, bound the drop in Y from p.
        d, q, Q, psi, phi, L, p, t, a, A, c = (
            self.d,
            self.q,
            self.Q,
            self.psi,
            self.phi,
            self.L,
            self.p,
            self.t,
            self.a,
            self.A,
            self.c,
        )
        M = d.sq() + Q * s.sq()
        K = I(4) / 3 + 3 * Q * s.sq() / 8
        k = 2 * K - 1
        if (k - t * d - a * M * A).lo <= 0:
            return False
        U = k * d + p * q * s.sq()
        V = (k * q - p * d) * s
        S, C = sincos(phi * s)
        T, D = sincos(pi * s)
        if part == 0:
            Y = (
                phi * U * sinc(phi * s)
                + (k * q - p * d) * C
                - a * M * pi * sinc(pi * s)
            )
            J = K - 1 + (K - a) * M + U * C - V * S - a * M * D
            return Y.lo > 0 and J.lo > 0

        h = 3 * Q / 4
        m1 = 2 * Q * s
        u1 = 2 * s * (h * d + p * q)
        v1 = k * q - p * d + 2 * h * q * s.sq()
        y1 = (u1 - phi * V) * S + (v1 + phi * U) * C - a * (m1 * T + pi * M * D)
        if y1.hi >= 0 or (part == 2 and (1 / L + c * y1).lo <= 0):
            return False
        u2 = 2 * (h * d + p * q)
        v2 = 6 * h * q * s
        j2 = h * (1 + M) + 2 * h * s * m1 + 2 * Q * (K - a)
        j2 += (u2 - 2 * phi * v1 - phi.sq() * U) * C
        j2 -= (v2 + 2 * phi * u1 - phi.sq() * V) * S
        j2 -= a * ((2 * Q - pi.sq() * M) * D - 2 * pi * m1 * T)
        return j2.lo > 0

    def high(self, x):
        # x = frequency - q. Enclose (C^2 - |Z|^2)/(M*(M-1)).
        # Restrict the input to x >= c*q^3. An empty intersection
        # needs no test because this lies in the preceding low range.
        d, q, Q, L, t, a, A, c = (
            self.d,
            self.q,
            self.Q,
            self.L,
            self.t,
            self.a,
            self.A,
            self.c,
        )
        if x.hi < (c * Q * q).lo:
            return True
        x = Box(max(x.lo, (c * Q * q).lo), x.hi)
        w = q + x
        K = I(4) / 3 + 3 * w.sq() / 8
        k = 2 * K - 1
        dr = x * (2 * q + x)
        v = A * x
        S, C = sincos(v)
        r = q * C + d * S - A.sq() * x * sinc(v / 2).sq() / 2
        j = d * C - A * (1 + q * x) * sinc(v)
        z = I(0, 1) if not (2 * q + x).lo else x / (2 * q + x)
        z = Box(z.lo, min(z.hi, B))
        val = (
            k
            - a
            + (K - 1).sq() * dr / (1 + dr)
            - a * k * z * (r.sq() + j.sq())
            + a * t * (1 + z) * j
        )
        # t^2*w^2/(M-1)= t^2 + q^4 / (L^2 * dr).
        # x >= c*q^3 implies dr >= 2*c*q^4.
        cost = (1 / (2 * c)).hi
        if dr.lo > 0:
            cost = min(cost, (Q.sq() / dr).hi)
        return (val - t.sq() - Box(0, cost) / L.sq()).lo > 0


def spectral(N=384):
    assert N > 0
    cnt = Counter()

    def cover(b, l, r, mode, dep=0):
        s = I(l, r)
        ok = b.high(s) if mode == 3 else b.low(s, mode)
        if ok:
            cnt[mode] += 1
            return
        if dep >= 19:
            raise ArithmeticError((b.q, s, mode, dep))
        m = (l + r) / 2
        cover(b, l, m, mode, dep + 1)
        cover(b, m, r, mode, dep + 1)

    for i in range(N):
        b = Band(F(i, N), F(i + 1, N))
        cover(b, F(0), F(4, 5), 0)
        cover(b, F(4, 5), F(1), 1)
        cover(b, F(1), F(b.W.hi, B), 2)
        cover(b, F(0), F(4), 3)
    print("Spectral bands", N, dict(cnt))


@lru_cache(maxsize=50000)
def power(x, h):
    # floor(B*x^(m/n)) by exact integer comparison
    m, n = h.numerator, h.denominator
    K = x.numerator**m * B**n // (x.denominator**m)
    l, r = 0, B + 1
    while r - l > 1:
        mid = (l + r) // 2
        if mid**n <= K:
            l = mid
        else:
            r = mid
    assert l**n <= K < (l + 1) ** n
    return l


def nonlinear(N=128):
    assert N > 0
    stats = Counter()
    u = F(16, 5)
    assert sum(u**j / factorial(j) for j in range(17)) + u**17 / factorial(17) / (
        1 - u / 18
    ) < F(193, 7)

    def outside(l, r, k=0):
        # Negative tail in x=sqrt((1+t)/(1-t)) <= 1/3.
        # u=(x^d-1)/d increases with both x and d.
        # At d=0 use log(x) >= 128*(1-x^(-1/128)) or u >= -8/5.
        x = I(l, r)
        t = (x.sq() - 1) / (1 + x.sq())
        if not lo:
            lower = (
                max(-F(8, 5), 128 * (1 - F(B, power(l, F(1, 128)))))
                if l >= F(1, 6)
                else -F(8, 5)
            )
        else:
            lower = max(-F(8, 5), (F(power(l, lo), B) - 1) / lo)
        upper = (F(power(r, hi) + 1, B) - 1) / hi
        if upper < lower:
            stats[2] += 1
            return
        u = I(lower, upper)
        y = Box(power(l, 2 - lo), power(r, 2 - hi) + 1)
        R = u - t
        g = 1 - 4 * y / (1 + x.sq()).sq()
        h2 = g.sq()
        T = t.sq()
        margin = t * R - R.sq() / 3 - d * t * T / 2 - 3 * d * T.sq() / 16
        error = 3 * (5 * h2.sq() / 4 + T.sq() / 5 - h2 * (d * u).sq()) / 8
        if (margin - error - T.sq() / 100).lo > 0:
            stats[0] += 1
            return
        if k >= 22:
            raise ArithmeticError((d, x, t, "outside", margin, error))
        mid = (l + r) / 2
        outside(l, mid, k + 1)
        outside(mid, r, k + 1)

    def inside(l, r, k=0):
        # t=T(u) lies in [-4/5,93/100]. V=(u-t-d*t^2/2)/t^3,
        # W=(u-t)/t^2, A=u/t and H=(R'(u)/t)^2 at t != 0.
        # Evaluate the continuous extensions by the inverse series.
        t = I(l, r)
        V = I(-tail, tail)
        for b in coeff[:2:-1]:
            V = b + t * V
        W = d / 2 + t * V
        A = 1 + t * W
        D = 1 + d * t * A
        if D.lo > 0:
            H = ((d * A + t) / D).sq()
            margin = V - W.sq() / 3 - 3 * d / 16
            cost = 3 * (5 * H.sq() / 4 + I(1) / 5 - H * (d * A).sq()) / 8
            if (margin - cost - I(1) / 100).lo > 0:
                stats[1] += 1
                return
        if k >= 21:
            raise ArithmeticError((d, t, "inside", V, W, D))
        mid = (l + r) / 2
        inside(l, mid, k + 1)
        inside(mid, r, k + 1)

    for i in range(N):
        lo, hi = F(i, N), F(i + 1, N)
        d = I(lo, hi)
        # Coefficient recurrence from (1-t^2)*U'(t)=1+d*U(t).
        # The 94 terms of V through degree 93 leave a remainder
        # t^94 times a quantity of absolute value <= 100/7 < 15.
        coeff = [I(0), I(1)]
        for j in range(1, 96):
            coeff.append((d * coeff[j] + (j - 1) * coeff[j - 1]) / (j + 1))
        tail = F(15)
        outside(F(0), F(1, 3))
        inside(F(-4, 5), F(93, 100))
    print("Nonlinear bands", N, dict(stats))


if __name__ == "__main__":
    nonlinear()
    spectral()
    print("All checks passed for the real exponent range n > 2.")
```

### audit_all.py

SHA-256 `8408d95d2da01c52fc16a32777e049b882dd76c95e9c8e1ca7c81a220b86a726`

```python
"""Independent Arb/SymPy audit for the full power range.
No import from the main certificate. Requires python-flint and sympy.
"""

from flint import arb as A, arb_series as Series, ctx
from collections import Counter
import sympy as sp

ctx.prec = 106
ctx.cap = 3
pi = A.pi()


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def nonlinear():
    count = Counter()

    # Around the origin work in u, using the expansion of (1+d u)^(2/d)
    # instead of the inverse function. For |u|<=1/2 we have |c_k|<=2.
    def small(l, r, depth=0):
        u = l.union(r)
        # Z consists of terms from u^3 onward with u^3 removed.
        Z = A(0, 4)
        for c in coef[:2:-1]:
            Z = c + u * Z
        D = 2 + 2 * u + u * u * (coef[2] + u * Z)
        M = 2 - coef[2] + u * (coef[2] - (1 - u) * Z)
        V = coef[2] - (1 - u) * Z - d * (2 + u * (coef[2] + u * Z)) / 2
        h = M / D
        j = 1 - u * h
        g = (d + u * j * j) / (1 + d * u)
        lhs = V / D + d * h * (1 + j + j * j) / 2 - (4 * h * h) / 3
        rhs = (
            3 * (5 * g**4 / 4 + j**4 / 5 - d * d * g * g) / 8
            + (3 * d / 16 + A(1) / 100) * j**4
        )
        if lhs > rhs:
            count["origin"] += 1
            return
        require(depth < 20, ("origin", d, u, lhs, rhs))
        m = (l + r) / 2
        small(l, m, depth + 1)
        small(m, r, depth + 1)

    for i in range(256):
        d = A(i).union(A(i + 1)) / 256
        coef = [A(1)]
        for k in range(48):
            coef.append(coef[-1] * (2 - k * d) / (k + 1))
        small(-A(1) / 2, A(1) / 2)

    def feedback(d, u):
        if d.is_zero():
            return u.tanh()
        x = 1 + d * u
        if x <= 0:
            return A(-1)
        return (x.log() / d).tanh()

    def large(dl, dh, l, r, depth=0):
        if dl * r < -1 or dl * l > 1:
            count["outside domain"] += 1
            return
        u = l.union(r)
        d = dl.union(dh)
        t = feedback(dh, l).union(feedback(dl, r))
        x = 1 + d * u
        if x > A(1) / 8:
            g = 1 - (1 - t * t) / x
        elif dl > 0 and x < 1:
            # At the boundary, use x^(2/d-1), with positive exponent.
            hi = (1 + dl * r) ** (2 / dh - 1)
            lo = A(0) if 1 + dh * l <= 0 else (1 + dh * l) ** (2 / dl - 1)
            g = 1 - lo.union(hi) * (1 - t) ** 2
        else:
            g = A(0, 10)
        R = u - t
        L = u * R - 4 * R * R / 3 - d * t**3 / 2 - (3 * d / 16 + A(1) / 100) * t**4
        H = 3 * (5 * g**4 / 4 + t**4 / 5 - d * d * u * u * g * g) / 8
        if L > H:
            count["outer"] += 1
            return
        require(depth < 42, ("outer", d, u, t, g, L, H))
        if dh - dl > 2 * (r - l):
            m = (dh + dl) / 2
            large(dl, m, l, r, depth + 1)
            large(m, dh, l, r, depth + 1)
        else:
            m = (l + r) / 2
            large(dl, dh, l, m, depth + 1)
            large(dl, dh, m, r, depth + 1)

    large(A(0), A(1), -A(13) / 8, -A(1) / 2)
    large(A(0), A(1), A(1) / 2, A(13) / 8)
    print("Nonlinear audit", dict(count), flush=True)


def spectrum():
    # An angular partition, no half-angle series. Derivatives in frequency
    # are computed from the original multiplier by formal differentiation.
    cnt = Counter()

    def band(lo, hi):
        psi = pi * lo.union(hi) / 2
        q = psi.sin()
        d = psi.cos()
        L = pi - psi + d * q
        A1 = 1 / psi.sinc()
        p = q * q / L
        t = q / L
        alpha = 3 * d / 2
        # Slightly different switch from that used in the submitted script.
        c = (
            A(74)
            / 100
            * (1 + (psi / 2).tan() ** 4)
            / (pi * L * (A(5) / 3 + 3 * q * q / 4 - alpha))
        )
        return psi, q, d, L, A1, p, t, alpha, c

    def low(l, h, x, y, mode, depth=0):
        psi, q, d, L, H, p, t, a, c = band(l, h)
        phi = pi - psi
        s = x.union(y)
        k = A(5) / 3 + 3 * (q * s) ** 2 / 4
        m = d * d + (q * s) ** 2
        ok = k - d * t > a * m * H
        if mode == 0:
            E = d * (phi * s).cos() - q * s * (phi * s).sin()
            F = d * (phi * s).sin() + q * s * (phi * s).cos()
            J = (
                (k + 1) / 2 * ((1 + E) ** 2 + F**2)
                - (1 + E)
                + p * s * F
                - a * m * (1 + (pi * s).cos())
            )
            Y = (
                k * (d * phi * (phi * s).sinc() + q * (phi * s).cos())
                - p * E
                - a * m * pi * (pi * s).sinc()
            )
            ok = ok and J > 0 and Y > 0
        else:
            u = Series([s, 1])
            e = (u * phi).cos() * d - (u * phi).sin() * q * u
            f = (u * phi).sin() * d + (u * phi).cos() * q * u
            K = (u * q) ** 2 * 3 / 8 + A(4) / 3
            R = e**2 + f**2
            J = (
                K * ((1 + e) ** 2 + f**2)
                - (1 + e)
                + u * p * f
                - R * a * (1 + (u * pi).cos())
            )
            Y = (2 * K - 1) * f - u * p * e - R * a * (u * pi).sin()
            ok = ok and Y[1] < 0 and J[2] > 0 and (mode != 2 or 1 / L + c * Y[1] > 0)
        if ok:
            cnt[mode] += 1
            return
        require(depth < 30, (mode, psi, s))
        if h - l > y - x:
            u = (l + h) / 2
            low(l, u, x, y, mode, depth + 1)
            low(u, h, x, y, mode, depth + 1)
        else:
            u = (x + y) / 2
            low(l, h, x, u, mode, depth + 1)
            low(l, h, u, y, mode, depth + 1)

    def high(l, h, x, y, depth=0):
        psi, q, d, L, H, p, t, a, c = band(l, h)
        if y < c * q**3:
            cnt[4] += 1
            return
        u = x.union(y)
        w = q + u
        M = d * d + w * w
        K = A(4) / 3 + 3 * w * w / 8
        k = 2 * K - 1
        if x >= A(1) / 2:
            # Direct determination of the amplitude from the unrotated phases.
            X = (k * d + t * w * w) - a * M * (H * w).cos()
            Y = (k - d * t) * w - a * M * (H * w).sin()
            C = K * (1 + M) - 1 - a * M
            ok = C > 0 and C * C > X * X + Y * Y
        else:
            # A different cancellation at the critical frequency, without
            # evaluating a modulus square of the interpolation residual.
            arg = H * u
            co = arg.cos()
            si = arg.sinc()
            z = A(0).union(A(1))
            if 2 * q + u > 0:
                z = (u / (2 * q + u)).intersection(z)
            im = d * co - (1 + q * u) * H * si
            re = co + z * (2 * d * H * si - H**2 * (arg / 2).sinc() ** 2 - co)
            D = (
                K**2
                - 2 * K * a
                - (K - 1) ** 2 / M
                + a * k * re
                + a * t * (1 + z) * im
                - t**2
            )
            ok = D > 1 / (2 * c * L**2)
            if not ok and u * (2 * q + u) > 0:
                ok = D > q**4 / (L**2 * u * (2 * q + u))
        if ok:
            cnt[3] += 1
            return
        require(depth < 40, ("high", psi, u))
        if 2 * (h - l) > y - x:
            mid = (h + l) / 2
            high(l, mid, x, y, depth + 1)
            high(mid, h, x, y, depth + 1)
        else:
            mid = (x + y) / 2
            high(l, h, x, mid, depth + 1)
            high(l, h, mid, y, depth + 1)

    for i in range(256):
        l, h = A(i) / 256, A(i + 1) / 256
        psi, q, d, L, A1, p, t, a, c = band(l, h)
        require(t < A(2) / 3 and (pi - psi) * c * q < A1, ("global", psi))
        if not d > A(5) / 8:
            require(
                (pi - psi) / (q + d * (pi - psi) / 2) < A(8) / 5, ("state range", psi)
            )
        low(l, h, A(0), A(4) / 5, 0)
        low(l, h, A(4) / 5, A(1), 1)
        low(l, h, A(1), (1 + c * q * q).upper(), 2)
        high(l, h, A(0), A(4))
    print("Frequency audit", dict(cnt), flush=True)


def symbolic():
    # Verify both determinant expansions without using the numerical code.
    K, a, b, X, Y = sp.symbols("K a b X Y")
    M = X**2 + Y**2
    k = 2 * K - 1
    C = K * (1 + M) - 1 - a * M
    Z2 = (k * X + b * Y - a * M) ** 2 + (k * Y - b * X) ** 2
    first = (
        (M - 1) * (K**2 - 2 * K * a)
        - (M - 1) * (K - 1) ** 2 / M
        - b**2
        + 2 * a * (k * (X - 1) + b * Y)
    )
    second = (
        (M - 1) * (k - a + (K - 1) ** 2 * (M - 1) / M)
        - b**2
        + 2 * a * b * Y
        - a * k * ((X - 1) ** 2 + Y**2)
    )
    require(
        sp.cancel(C * C - Z2 - M * first) == 0 and sp.cancel(first - second) == 0,
        "determinants",
    )
    q, x, L = sp.symbols("q x L")
    z = x / (2 * q + x)
    require(
        sp.cancel(
            (q * (q + x) / L) ** 2 / (x * (2 * q + x))
            - (q / L) ** 2
            - q**4 / (L**2 * x * (2 * q + x))
        )
        == 0,
        "cost",
    )
    require(
        sp.cancel(2 * q * (q + x) / L / (2 * q + x) - q / L * (1 + z)) == 0,
        "mixed term",
    )
    d, P, N, u, t, v = sp.symbols("d P N u t v")
    # Static algebra, derivative weighting, and the final square.
    r0 = u - t
    g, v0 = sp.symbols("g v0")
    require(
        sp.expand(u * r0 - 4 * r0**2 / 3 - (t * r0 - r0**2 / 3)) == 0,
        "nonlinear square",
    )
    require(
        sp.expand(
            5 * g**4 / 4
            + v0**4 / 5
            - g * g * v0 * v0
            - (5 * g * g - 2 * v0 * v0) ** 2 / 20
        )
        == 0,
        "Young",
    )
    require(
        sp.expand(
            3 * d * N**2 / 4
            - 3 * d * N * v / 4
            + 3 * d * v**2 / 16
            - 3 * d * (N - v / 2) ** 2 / 4
        )
        == 0,
        "energy",
    )
    # The coefficient of the linear term in omega - q vanishes.
    require(sp.cancel(q + q * (-d - P) / (P + d)) == 0, "stationary zero")
    print(
        "Both determinant forms, mixed and cost terms, nonlinear, Young and square identities passed."
    )


if __name__ == "__main__":
    symbolic()
    nonlinear()
    spectrum()
```
