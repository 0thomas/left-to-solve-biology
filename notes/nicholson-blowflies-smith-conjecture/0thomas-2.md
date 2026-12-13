# Global and critical dynamics of two scalar delay equations

**0thomas with OpenAI Codex · 13 December 2026.** Mathematical supplement to [Nicholson candidate 6223](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2) and the [all-exponent Mackey–Glass argument](https://github.com/0thomas/left-to-solve-biology/blob/8d77730a354d32ea543101f4572b9aa8676e0769/notes/mackey-glass-decreasing-local-implies-global/0thomas-3.md). The statements are proposed results for review. The exact interval in candidate 6223 measures its own finite list. The arithmetic replay has passed and a separate reviewer is needed. This supplement gives separate analytical deductions.

The first ten sections give the mathematical extension. The [replay guide](#replaying-the-nicholson-proof-and-its-checks) and the [supplementary sources](#supplementary-sources) follow. Neither a notebook service nor a network connection is needed to run the local checks. The extra code below is separate from the primary submission.

## 1. Statements and normalization

In the Nicholson equation write $K=\log q>0$ and $c=K-1$. In the decreasing Mackey–Glass equation keep the numerator fixed at 2 and allow any real $n>0$. Use $h$ for either original delay. The two equations are

$$
 \begin{aligned}
 x'(t)&=-x(t)+x(t-h)e^{K-x(t-h)},\\
 x'(t)&=-x(t)+2/(1+x(t-h)^n).
 \end{aligned}
$$

The history space is $C([-h,0],[0,\infty))$ with its supremum metric. Omit the identically zero history for Nicholson. Denote the desired equilibrium by $x_*$, respectively $K$ and $1$. Put $a=c$ or $n/2$, respectively.

* If $a\le1$, every history converges to $x_*$ for each finite delay.
* If $a>1$, every history converges to $x_*$ precisely for
$$
 0\le h\le h_*=\frac{\arccos(-1/a)}{\sqrt{a^2-1}} .
$$

For each fixed $h>h_*$ a dense countable intersection of relatively open sets consists of histories that fail to converge. This includes delays at subsequent linear crossings.
* Attraction on the closed stable side is uniform on compact parameter sets for histories bounded above, with a common strictly positive lower bound for Nicholson. The equilibrium is Lyapunov stable, including at the first crossing.
* For fixed $a>1$ there is an estimate on these families, uniform over the closed delay interval,
$$
 \sup_{-h\le u\le0}|x(t+u)-x_*|
 \le C(1+t)^{-1/2}\exp(-\eta(h_*-h)t)
 \qquad(t\ge0), \tag{A}
$$
where $C,\eta>0$. An individual nonnegative nonzero Nicholson history becomes strictly positive after one delay, so an individual estimate follows too.
* At $h=h_*$ there is a dichotomy between exponential convergence and an explicit oscillatory asymptotic formula. The oscillatory formula holds on a residual set of histories, giving the sharp power in (A). The word “residual” refers to Baire category and makes no probability assertion.

* For each fixed $a>1$ an orbitally stable family of small periodic solutions exists just above the first crossing. Section 9 gives its direction and angular frequency.

For $a>1$ put
$$
 d=1/a,\quad \nu=\sqrt{1-d^2},\quad
 \phi=\arccos(-d),\quad P=\phi/\nu,\quad s=at,\quad H=ah .
$$
Use $z(s)=x(s/a)-K$ in the first equation and $z(s)=a(x(s/a)-1)$ in the second. Both have the form
$$
 z'(s)+d z(s)=-T(z(s-H)),\qquad R(u)=u-T(u)=b u^2+e u^3+O(u^4). \tag{B}
$$

For Nicholson and Mackey–Glass, respectively, the data are
$$
 \begin{aligned}
 T_{\rm N}(u)&=1+d-(1+d+du)e^{-u},
 & b_{\rm N}&=(1-d)/2,& e_{\rm N}&=(2d-1)/6,\\
 T_{\rm M}(u)&=\tanh(\log(1+du)/d),
 & b_{\rm M}&=d/2,& e_{\rm M}&=(1-d^2)/3.
 \end{aligned}
$$
The second expression extends continuously to $-1/d$. Only local smoothness around zero is needed for the rate proof.

**The critical asymptotic.** Define
$$
 \zeta=e^{-i\phi}=-d-i\nu,\qquad
 b_0=\frac{2b}{1+d},\qquad b_2=\frac{b\zeta^2}{d+2i\nu+\zeta^2},
 \qquad
 \Gamma=\frac{\zeta\{2b(b_0+b_2)+3e\}}{1-P\zeta}.
$$
Write $g=-\operatorname{Re}\Gamma>0$. At $H=P$, every solution either converges exponentially or for some real $\theta$ satisfies
$$
 z(s)=\frac{2}{\sqrt{2g s}}
 \cos\!\left(\nu s+\frac{\operatorname{Im}\Gamma}{2g}\log s+\theta\right)
 +O(s^{-1}). \tag{C}
$$
Here and below the asymptotic is in the scaled variables. For the second equation divide the right side by $a$ to obtain $x(t)-1$. Sections 4–8 give a proof by a time map on histories, including the coefficient and the size of the exceptional set.

## 2. A common pointwise proof of the nonlinear step

For Nicholson use (1)–(8) and the notation in [the candidate](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2). This section converts the upper-$d$ test to exactly the pair and triple tests of the lower-$d$ argument. It also works for the second equation by using the scalar inequality in its [all-exponent proof](https://github.com/0thomas/left-to-solve-biology/blob/8d77730a354d32ea543101f4572b9aa8676e0769/notes/mackey-glass-decreasing-local-implies-global/0thomas-3.md). Take $\alpha=3d/2$, $L=3/8$, $k=4/3-2\alpha$, $G=A=\alpha$ and $C=2\alpha$. Here $A$ is a real coefficient. Write $g_0=R'$, $p=T(u)$ and $q_1=T(v)$. To distinguish a Young parameter from the time scale write $\ell$ for $a$ in inequality (8) of the candidate. Put
$$
 \begin{aligned}
 D(u)&=L\left(\ell g_0(u)^4+\frac{p^4}{4\ell}-d^2u^2g_0(u)^2\right),\\
 F(u,v)&=-2dL\int_0^u r g_0(r)^2\,dr,\qquad
 W(u,v)=-L\,p^4/(4\ell).
 \end{aligned}
$$
With $U=-du-q_1$, $V=-dv-T(w)$ the left minus right side in (6) becomes
$$
 D(u)+F_u U+F_v V+W(u,v)-W(v,w)-L g_0(u)^2U^2
   = \frac{L}{4\ell}(2\ell g_0(u)^2-q_1^2)^2.
$$
This is nonnegative, pointwise. For the pair, direct expansion gives
$$
 E(u,v)=uR(u)+vR(v)-\tfrac43(R(u)^2+R(v)^2)+\alpha(p+q_1)^2 .
$$
After the two scalar inequalities have been applied, the terms beyond the strict fourth-power margin in (7) are at least
$$
 \alpha(p+q_1)^2+b(p^3+q_1^3)+\frac{9b^2}{8\alpha}(p^4+q_1^4).
$$
This expression equals
$$
 \alpha\left(p+q_1+\frac{b}{2\alpha}(p^2-pq_1+q_1^2)\right)^2
 +\frac{b^2}{8\alpha}(p+q_1)^2(7p^2-10p q_1+7q_1^2).
$$
The last quadratic is $2(p^2+q_1^2)+5(p-q_1)^2$. For the second equation $\ell=5/4$ and $9b^2/(8\alpha)=3d/16$. Its remaining margin is $T(u)^4/100$, bounded below by a positive constant times $u^4$ on the state interval by continuity of $T(u)/u$ and positivity, including at zero by extension.

Hence both signs have a finite pointwise form. For a periodic trajectory, use Parseval on the period circle in (4), integrate the triple inequality at the physical shifts $0,H,2H$, and the pair inequality at the shift $H+(\pi-\phi)/\nu$. The $F$ term integrates to zero by the fundamental theorem of calculus and $W$ by translation. The two occurrences of $\int D$ cancel and a positive multiple of $\int z^4$ is at most zero. This uses precisely the periodic alternative stated in [Liz and Röst (2010), Section 2.2, p. 1424](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=3) when the S-map reduction applies. The compact cutoff argument in Section 9 of the candidate gives the corresponding conclusion on a complete trajectory.


## 3. Complete solutions and uniformity

For Nicholson, consider any entire solution bounded above and separated from zero. The compact closure of all its translates in local uniform convergence consists of solutions by the integral equation. Compactness follows from the uniform derivative bound. Let $l,r$ be the infimum and supremum of its current values. They are attained in that closure. If the range is not constant then $l<K<r$, by the extremum argument in Section 2 of the candidate. At a minimum of an extremizing trajectory the delayed input $y$ satisfies $f(y)=l$ for $f(y)=y e^{K-y}$. It must satisfy $y>K$, since $f(y)>y$ below $K$. At a maximum the delayed input is below $K$ by the reverse argument. Integrating over the preceding delay gives
$$
 l\ge e^{-h}K+(1-e^{-h})\min_{[l,r]}f,\qquad
 r\le e^{-h}K+(1-e^{-h})\max_{[l,r]}f .
$$
For $K>1$ put $g_1=e^{-h}K+(1-e^{-h})f$. We have $r\le g_1(1)$ and $l\ge g_1(r)\ge g_1(g_1(1))$, since $g_1(l)>l$, the minimum is at an endpoint and $g_1$ decreases to the right of $K$. These are exactly the starting inequalities needed in Section 3 of the candidate. Its refinements use extrema of trajectories in the same closure, so they apply verbatim. Section 9 then forces the solution to be constant. For $K\le2$ the direct extremum argument of its Section 2 already suffices. For Mackey–Glass the corresponding conclusion on entire bounded nonnegative solutions is proved directly in the linked all-exponent argument.

For the uniform assertion, suppose a sequence of allowed parameters in a compact set, uniformly bounded histories as specified in Section 1 and times $t_j\to\infty$ violate attraction by a fixed amount in current value. The original feedback is uniformly bounded on the nonnegative axis on this parameter set. Thus solutions are uniformly bounded, and for Nicholson a common lower bound persists. Indeed choose a common upper bound $B>\max K+1$, and choose a positive number below the common initial minimum, 1, all $K$ and all $B e^{K-B}$. At a first hit its derivative would be strictly positive by unimodality. Translating by $t_j$, passing to convergent parameters and taking a diagonal subsequence now gives a bounded entire solution with the prohibited value at zero. Delayed arguments pass to the limit by local uniform convergence and equicontinuity. This is a contradiction. Uniformity for segments follows as the delays are bounded. Uniform Lyapunov stability follows by applying uniform attraction to a bounded neighborhood of the equilibria and using the local Lipschitz bound and Grönwall on the remaining finite time interval.

**A check at the limiting gain.** Taking $d=0$ in (B) with the first feedback gives Wright's equation after $y=-z$ and rescaling a positive delay to 1.
$$
 y'(t)=-H\big(e^{y(t-1)}-1\big).
$$
For $H\le\pi/2$ the lower-$d$ part of candidate 6223 also proves convergence in this known case. In the time variable with delay $H$, $y'\le1$, and after one delay $y(s)>H$ implies $y'(s)<0$. Hence $y$ is bounded above, giving a derivative lower bound $-C$ and, after another delay, $y(s)<-CH$ implies $y'(s)>0$. For a compact limit set, at an extremum the value one delay earlier is zero. Integrating gives $\sup y\le H$ and $-\inf y\le H(e^{H}-1)$. These agree with the first cap construction at $d=0$, with $V=H$ before taking a uniform upper bound. In the improvement step $p=0$ follows from $J(p)=0$. In the second bisection $w=0$ suffices. All frequency and state tests include the endpoint $d=0$ and the cutoff proof applies. This provides a consistency check against the [previously proved Wright conjecture](https://arxiv.org/abs/1704.00029).

## 4. Linear modes and a coordinate on histories

Return to $0<d<1$ and fix it. Write $X=C([-1,0],\mathbb R)$, with time in units of one delay for representing segments. Unless specified, derivatives and frequencies use the scaled time $s$. For $H>0$ the linearization of (B) has characteristic function
$$
 \Delta_H(\lambda)=\lambda+d+e^{-H\lambda}.
$$
If $\lambda=u+iv$ is a root with $u\ge0$, take $v\ge0$ by conjugation. A real root here is impossible. The modulus gives $v\le\nu$. The phase gives
$$
 Hv+\arctan\frac{v}{d+u}=(2j+1)\pi
$$
for some nonnegative integer $j$. For $H\le P$ the left side is at most $P\nu+\arctan(\nu/d)=\pi$, with equality only at $H=P,u=0,v=\nu$. This pair of imaginary roots is simple. The branch $\lambda(H)$ through $i\nu$ satisfies
$$
 \lambda'(P)=-\frac{i\nu(d+i\nu)}{1+P(d+i\nu)},\qquad
 \operatorname{Re}\lambda'(P)=\frac{\nu^2}{|1+P(d+i\nu)|^2}>0 .
$$

Write $Z_s(\xi)=z(s+H\xi)$ for $-1\le\xi\le0$. Define a complex linear functional using $\lambda=\lambda(H)$ near $P$,
$$
 p_H(v)=
 \frac{v(0)-H\int_{-1}^0 e^{-\lambda H(1+\xi)}v(\xi)\,d\xi}
 {1-H e^{-\lambda H}} .
$$
Let $A(s)=p_H(Z_s)$. Differentiation of this moving integral using (B) gives the exact equation
$$
 A'(s)=\lambda A(s)+\frac{R(z(s-H))}{1-H e^{-\lambda H}}. \tag{D}
$$
In particular $p_H$ sends $e_H(\xi)=e^{\lambda H\xi}$ to 1 and the conjugate mode to zero, the latter by (D) for the linear equation. Set $J_H(A)=A e_H+\bar A\bar e_H$ and $\Pi_H=J_H p_H$ on real histories. This is a real projection, commuting with the linear solution maps.

We give the spectral details to handle the neutral case. The one-delay linear map $L_H$ is compact by the uniform derivative bound on its image of the unit ball. A nonzero eigenvalue $\mu$ on the complexification requires
$$
 \mu v(\xi)=e^{-dH(1+\xi)}v(0)-H\int_{-1}^{\xi} e^{-dH(\xi-r)}v(r)\,dr .
$$
Thus $v'=H(-d-1/\mu)v$ and $\mu v(-1)=v(0)$. These give exactly the exponential modes for characteristic roots, with $\mu=e^{H\lambda}$. At $H=P$ the restriction to $\ker p_P$ on real histories therefore has spectral radius less than one. Indeed its complexification excludes both modes because it imposes both conjugate functionals. Compactness excludes accumulation away from zero. This argument also excludes generalized neutral vectors, since the complementary invariant projection already isolates both eigenmodes.

Choose
$$
 r_0=2\pi/\phi>2,\qquad T_0=r_0 P=2\pi/\nu .
$$
Let $\mathcal P_H$ be the nonlinear time-$r_0 H$ map on $X$ and $\mathcal L_H$ its derivative at zero. In delay units the equation is $\dot z=-H(dz+T(z(\cdot-1)))$. The method of steps expresses the solution on each of finitely many unit intervals by an exponential and a bounded integral of a smooth superposition operator on continuous functions. Hence the map and its finite-time trajectories depend smoothly on $H$ and on histories near zero with bounded derivatives through order four, on a sufficiently small neighborhood. This representation also extends to $H=0$ as a constant output history given by the initial endpoint.

At $H=P$ the stable restriction of $\mathcal L_P$ has exponentially decaying powers, since any total time can be split into whole delay lengths and a bounded remainder. For $B_P=\mathcal L_P(I-\Pi_P)$ choose an equivalent norm on $X$ given by
$$
 \|v\|_*=\sup_{j\ge0}\rho^{-j}\|B_P^j v\|_\infty
$$
for some $\rho<1$ above its spectral radius. Thus $\|B_P\|_*\le\rho$. By norm continuity, $B_H=\mathcal L_H(I-\Pi_H)$ has norm at most $\rho_1<1$ in a neighborhood of $P$. No compactness of the nonlinear time map is required here.


## 5. Computing the first nonzero change over a period

For a complex amplitude $A$ write
$$
 \begin{aligned}
 u_A(s)&=A e^{i\nu s}+\bar A e^{-i\nu s},\\
 v_A(s)&=b_0|A|^2+b_2 A^2e^{2i\nu s}+\bar b_2\bar A^2e^{-2i\nu s}.
 \end{aligned}
$$
The second function solves the forced linear equation with right side $b\,u_A(s-P)^2$. Substitution of the constant and second harmonics gives the displayed $b_0,b_2$ in Section 1. In particular $|d+2i\nu+\zeta^2|^2=(1+d)^2(5-4d)>0$. Define a quadratic correction in $X$ by
$$
 Q(A)(\xi)=v_A(P\xi),\qquad Q_H(A)=(I-\Pi_H)Q(A).
$$
Use the coordinates $A=p_H(v)$, $w=(I-\Pi_H)v-Q_H(A)$. Then $v=J_H(A)+Q_H(A)+w$ and $p_H(w)=0$. These coordinates and their inverse bound the size of the state by comparable multiples of $|A|+\|w\|_*$ near zero, uniformly in $H$.

**At the critical parameter.** Start at $w=0$ and $H=P$. The trajectory through time $T_0$ is
$$
 z(s)=u_A(s)+v_A(s)-u_{p_P(Q(A))}(s)+O(|A|^3)
 \qquad(-P\le s\le T_0).
$$
Indeed the displayed terms have the prescribed history, and substitution in (B) leaves a uniformly cubic error. The integral equation on this fixed interval gives the stated remainder. All three displayed terms are periodic with period $T_0$. This gives $w^+=O(|A|^3)$ after the step.

To compute $A^+$, integrate (D) against $e^{-i\nu s}$. The quadratic contribution from $u_A^2$ has no first harmonic. The product of $u_A$ with the subtracted first harmonic has none either. The first coefficient in $2b\,u_A v_A+e u_A^3$ is
$$
 (2b(b_0+b_2)+3e)\,A|A|^2.
$$
Shifting by $P$ multiplies it by $\zeta$. Thus $A^+=A+T_0\Gamma A|A|^2+O(|A|^4)$. The use of a full period removes all nonresonant quadratic terms even when the phase of a single delay is a rational multiple of $\pi$.

**Sign for every gain.** Put $D_0=2(1+d)(5-4d)$. Direct expansion gives
$$
 \Gamma=-\frac{(P+d+i\nu)(X+2i\nu Y)}{D_0\,|1-P\zeta|^2},
$$
where
$$
 \begin{aligned}
 X_{\rm N}&=6-19d+27d^2-10d^3-2d^4, &Y_{\rm N}&=(1-d)^3,\\
 X_{\rm M}&=10+2d-7d^2-8d^3+6d^4,&Y_{\rm M}&=d^2(1-d).
 \end{aligned}
$$
For $t=d/(1-d)$, the coefficients in increasing order of $(1+t)^4X$ and $(1+t)^5(3X-4(1-d^2)Y)$ after the substitution $d=t/(1+t)$ are
$$
 \begin{aligned}
 {\rm N}:&\quad (6,5,6,11,2),\qquad (14,25,33,51,39,6),\\
 {\rm M}:&\quad (10,42,59,24,3),\quad (30,156,299,241,81,9).
 \end{aligned}
$$
Thus $X>0$ and $(P+d)X-2\nu^2Y>0$ since $P\ge\pi/2>3/2$. This proves $g>0$ in (C).

**Detuning and a stable component.** Set $\delta=P-H\ge0$, $\mu_H=e^{\lambda(H)r_0 H}$, $x=|A|$ and $y=\|w\|_*$. The preceding expansions and smoothness imply uniformly for small $x,y,\delta$ that
$$
 \begin{aligned}
 A^+&=\mu_H A+T_0\Gamma A|A|^2+
       O(x^4+\delta x^2+xy+y^2),\\
 w^+&=B_H w+O(x^3+\delta x^2+xy+y^2).
 \end{aligned} \tag{E}
$$
Here the second remainder uses the equivalent norm. To see the parameter dependence, first take $w=0$. The linear part is exactly $(\mu_H A,0)$ and the coefficients of order two and three vary by $O(\delta)$ on this two-dimensional domain. For a nonzero $w$, the derivative on its subspace at zero is exactly $(0,B_H)$ by invariance. Bounded second derivatives give the remaining terms.

## 6. A uniform convergence rate below and at the threshold

The derivative at the crossing gives $|\mu_H|\le 1-\sigma\delta$ with some $\sigma>0$ for sufficiently small $\delta$. Using $g>0$ in (E) and shrinking the neighborhood, we obtain
$$
 (x^+)^2\le x^2-c_1(\delta x^2+x^4)+C_1y^2,\qquad
 (y^+)^2\le \rho_2^2 y^2+C_2(x^6+\delta^2 x^4)
$$
with $c_1>0$ and $\rho_1<\rho_2<1$. Indeed the leading cubic contributes $2T_0\operatorname{Re}(\bar\mu_H\Gamma)x^4$, which is strictly negative. Terms in $\delta x^3,x^5$ can be absorbed, and $x^2 y\le\epsilon x^4+y^2/(4\epsilon)$. In the second inequality absorb $O((x+y)y)$ into the strict linear contraction before squaring.

Take $M>2C_1/(1-\rho_2^2)$ positive and then shrink the neighborhood again. For $E=x^2+My^2$ we get
$$
 E^+\le E-c_2(\delta E+E^2)
$$
for some $c_2>0$. Indeed the term $MC_2(x^6+\delta^2 x^4)$ costs at most half the available fourth-order decrease, and $y^2$ controls $\delta y^2$ and $y^4$ locally. A sufficiently small sublevel set stays in the chart. The inequality for reciprocals gives $E_j\le E_0/(1+c_2 j E_0)$ until any zero, which then persists. On the second half of the iterates use the factor $1-c_2\delta$. Combining the estimates yields
$$
 \|Z_{jr_0H}\|_\infty\le
 C\frac{\|Z_0\|_\infty}{\sqrt{1+j\|Z_0\|_\infty^2}}e^{-c_3\delta j}
$$
with uniform positive constants. The time between samples is bounded above and below by positive constants. Finite-time Lipschitz bounds extend this estimate to the intermediate segments. Section 3 gives a uniform entrance time into the chart for the families in (A).

For the remaining delays we separate a neighborhood of zero because one delay length then corresponds to a vanishing time step. On any compact subinterval of $(0,P)$, norm continuity of the one-delay maps and the spectral radius formula give a finite cover by neighborhoods on each of which a fixed power has norm below $1/2$. Nonlinear maps then contract by at most $3/4$ on uniform small balls over those neighborhoods. This gives uniform exponential decay there. For small $H$ use an elementary comparison. Once the trajectory is small, for $s\ge H$ we have
$$
 |z(s)-z(s-H)|\le H(d+2)\sup_{s-2H\le r\le s}|z(r)|,\qquad
 |R(z(s-H))|\le\epsilon |z(s-H)|.
$$
Consequently the upper right derivative of $|z|$ is at most
$$
 -(1+d)|z(s)|+\big(H(d+2)+\epsilon\big)\sup_{s-2H\le r\le s}|z(r)|.
$$
Choose $H_0,\epsilon,\gamma>0$ so that $\gamma+(H_0(d+2)+\epsilon)e^{2\gamma H_0}<1+d$. Comparison at a first contact with a strictly larger multiple of $e^{-\gamma s}$ proves exponential decay uniformly for $H\le H_0$. Indeed the derivative at contact must be at least that of the comparison function, contrary to the displayed bound. Time zero of this argument may be taken after uniform entrance and a further $2H_0$. At zero delay the same estimate is immediate. Reducing the exponential constant absorbs the algebraic factor on this compact range. Rescaling gives (A).


## 7. Sharp asymptotics at $H=P$

Consider a tail in the small invariant chart of Section 6. At $\delta=0$, (E) gives $y^+\le \rho_3 y+C x^3$ for some $\rho_3<1$. Choose $D>C/(1-\rho_3)$. In the region $y\le D x^3$ we have $x^+\ge x(1-C' x^2)$ with a constant depending on $D$. Hence $y^+\le (\rho_3 D+C)x^3\le D(x^+)^3$ for sufficiently small $x$. This region is forward invariant. If a tail never enters it, $y$ decays geometrically by the factor $\rho_3+C/D<1$. Then so does $x$ by $x^3<y/D$. If the region is entered at the origin the solution remains zero. All these cases give exponential convergence.

In every other case $x>0$ thereafter, and (E) becomes
$$
 A_{j+1}=A_j\big(1+T_0\Gamma x_j^2+O(x_j^3)\big).
$$
Thus $x_{j+1}^{-2}-x_j^{-2}=2T_0g+O(x_j)$. Section 6 gives $x_j=O(j^{-1/2})$, so summation yields
$$
 x_j^{-2}=2T_0g j+O(\sqrt j),\qquad
 x_j^2=(2T_0g j)^{-1}+O(j^{-3/2}).
$$
Choose a continuous lift of the arguments along the small steps by using the logarithm near 1. Its increment is $T_0\operatorname{Im}\Gamma\,x_j^2+O(x_j^3)$. The summable remainder has tail $O(j^{-1/2})$. Hence
$$
 \arg A_j=\frac{\operatorname{Im}\Gamma}{2g}\log j+\theta_0+O(j^{-1/2}).
$$
For $0\le r\le T_0$, the finite-time linear approximation gives $z(jT_0+r)=2\operatorname{Re}(A_j e^{i\nu r})+O(x_j^2)$ with a uniform remainder. Since $\nu T_0=2\pi$, changing to $s=jT_0+r$ gives (C), absorbing constants and any initial time translation in the phase. The alternatives are distinct since the leading cosine attains absolute value one arbitrarily late.

## 8. Exceptional histories and instability after the crossing

Use the open set of strictly positive original histories and the one-delay nonlinear map $P_H$ in the scaled variables. It is continuously differentiable there. Its linearization at the equilibrium is $L_H$ of Section 4.

**Dense range at enough input histories.** The derivative of a one-delay map at $v$ acts by
$$
 w(\xi)=e^{-dH(1+\xi)}u(0)+
 \int_{-1}^{\xi} e^{-dH(\xi-r)}m(r)u(r)\,dr,\qquad
 m(r)=-H T'(v(r)).
$$
If the continuous function $m$ has only finitely many zeros, this operator has dense range. To approximate any $C^1$ target $w$, set $f=w'+dH w$. Choose continuous cutoffs $\chi_j$ between zero and one which vanish in neighborhoods of the zeros and of 0, and equal one outside shrinking neighborhoods. Use
$$
 u_j=\chi_j f/m+(1-\chi_j)w(-1)
$$
with the first term set to zero where the cutoff vanishes. Then $u_j(0)=w(-1)$ and $m u_j\to f$ in $L^1$ by dominated convergence. The resulting outputs converge uniformly to the target. Density of $C^1$ proves the assertion.

For the Mackey–Glass equation $T'$ is positive on the strictly positive original range. For Nicholson its only zero corresponds to original state 1. In every open ball choose a strictly positive nonconstant polynomial history. Each successive segment extends real analytically to a neighborhood of its closed interval by the integral formula for one step. No such segment can be constant. That would make the feedback constant on the image of the preceding segment, which is an interval, and the feedback has no constant interval. By induction the previous input would have been constant. Thus every segment has only finitely many points at the critical state. A finite composition of bounded linear operators with dense range still has dense range, so every open ball contains points where the derivative of any required finite iterate has dense range.

**At the first crossing.** In an equivalent maximum norm, $L_P$ is an isometry on its two-dimensional center space and has norm $\rho<1$ on the complement. Use $|p_P|$ on the former and the supremum-of-powers norm of Section 4 for the stable part of the one-delay map. Fix a rational $\beta\in(0,1)$, and choose a closed ball about zero, inside the open state domain, on which $P_P-L_P$ has Lipschitz constant $\epsilon$ with $1-\epsilon>\max(\rho+\epsilon,\beta)$. For differences whose center norm is at least their stable norm, the image center norm is at least $1-\epsilon$ times the original center norm. The stable norm of the image difference is at most $\rho+\epsilon$ times that same original norm. Thus this cone persists while both orbits remain in the ball.

For integers $n\ge0$, $m\ge1$, let $F_{n,m,\beta}$ consist of inputs whose iterates from time $n$ onward stay in this ball and obey $\|P_P^{n+j}v\|\le m\beta^j$ for all $j\ge0$. This set is relatively closed. Two points of its image at time $n$ cannot have a distinct difference in the cone, since $(1-\epsilon)^j$ eventually exceeds every constant multiple of $\beta^j$. The set therefore has empty interior. Otherwise an interior point with dense derivative range for $P_P^n$ would admit a direction mapping into the strict cone, giving such a difference under a small perturbation. All exponentially convergent histories belong to the countable union of these sets. Baire's theorem proves the residual assertion in (C).

**Above the first crossing.** For $H>P$ let $v(u)=\sqrt{e^{-2Hu}-(d+u)^2}$ for $u\ge0$ up to the unique zero of the radicand. The continuous function $Hv(u)+\arctan(v(u)/(d+u))$ decreases from a value greater than $\pi$ to zero. At an interior point it equals $\pi$. The modulus and phase then give a root with positive real part, so $L_H$ has an eigenvalue of modulus greater than one.

Split off the finite-dimensional real spectral subspace for all moduli greater than one by the spectral decomposition for compact operators. Include all unit-modulus modes in the complement. Choose $1<\beta<\alpha$ below the least expanding modulus. On the expanding subspace take the equivalent norm $\sup_{j\ge0}\alpha^j\|L_H^{-j}u\|_\infty$, and on the complement $\sup_{j\ge0}\beta^{-j}\|L_H^j w\|_\infty$. These are finite and equivalent by the spectral radius formula. In the corresponding maximum norm use a closed ball where the nonlinear remainder has Lipschitz constant $\epsilon<(\alpha-\beta)/2$. The cone of differences dominated by the expanding component now persists and expands by at least $\alpha-\epsilon>1$. Two trajectories staying in that ball can never have a distinct difference in this cone. The same dense-range argument gives empty interior for each relatively closed set of inputs staying in the ball after a fixed iterate. Their union includes all histories converging to equilibrium. A converging trajectory must tend to an equilibrium by the equation, and zero is excluded in Nicholson by persistence. This proves residual nonconvergence.

Finally the strictly positive histories are open and dense in the nonnegative history space. A relatively open dense subset of the former is open and dense in the latter. The Baire conclusions extend to the stated history spaces.

## 9. A stable family of periodic solutions immediately above the threshold

The same complex coefficient gives a second check of the side of the bifurcation. Continue $H$ to both sides of $P$. For every sufficiently small $\rho>0$ there is a positive, orbitally asymptotically stable periodic solution with
$$
 \begin{aligned}
 H(\rho)&=P+\frac{g}{\operatorname{Re}\lambda'(P)}\rho^2+O(\rho^3),\\
 \Omega(\rho)&=\nu+
 \left(\operatorname{Im}\Gamma+
 \frac{g\operatorname{Im}\lambda'(P)}{\operatorname{Re}\lambda'(P)}\right)\rho^2+O(\rho^3),\\
 z(s)&=2\rho\cos(\Omega(\rho)s)+O(\rho^2).
 \end{aligned} \tag{F}
$$
The phase is chosen by $p_H(Z_0)=\rho$ real and positive. Here $\Omega$ is the angular frequency in scaled time. This branch supplies a periodic witness for every delay in a small right neighborhood. It supplies none in the open stable region.

**Construction.** Let $S_0=4T_0$. Use the solution map at a variable time $S$ near $S_0$ in the coordinates of Section 5. The longer time allows differentiation with respect to the output time even for merely continuous histories. Indeed in delay units the integral equation first gives smooth dependence into continuous paths on a common bounded interval by the method of steps. On any subinterval strictly after $j$ delay lengths one then has smooth dependence into $C^{j+1}$ by successively differentiating (B). Since $S_0/P>8$, the entire output segment is strictly after six delay lengths for nearby parameters. In particular the map in $(S,H,v)$ is at least $C^4$. Identify the moving stable complements with the one at $P$ by the restriction of $I-\Pi_H$, an isomorphism for close projections. To see invertibility, the composition with the reverse restriction is close to the identity on either space.

Near zero solve the stable component of the fixed point equation $w^+=w$ as $w=W(A,H,S)$ by the implicit function theorem. At $(P,S_0)$ the linear part on that component is a strict contraction in the norm from Section 4, since it is the fourth power there. At every nearby $(H,S)$ the off-diagonal linear blocks vanish by (D). Thus $W(0,H,S)=0$ and $D_AW(0,H,S)=0$. At the central parameters the fourth iterate of (E) gives $W(A,P,S_0)=O(|A|^3)$ and center increment $S_0\Gamma A|A|^2+O(|A|^4)$.

Put $A=\rho$ real, substitute $W$ and divide the remaining complex equation $A^+-A=0$ by $\rho$, extending by integration of its derivative at zero. At $\rho=0$ the expression is $e^{\lambda(H)S}-1$. The two derivative columns in $(H,S)$ at $(P,S_0)$ are $S_0\lambda'(P)$ and $i\nu$, independent over the reals. The implicit function theorem gives a unique nearby pair $(H(\rho),S(\rho))$. Its first derivatives vanish at zero and the order-two equation is
$$
 S_0\lambda'(P)(H-P)+i\nu(S-S_0)+S_0\Gamma\rho^2=O(\rho^3).
$$
Hence $H(\rho)$ is strictly increasing for small positive $\rho$ and (F) follows with $\Omega=8\pi/S$. In particular $W=O(\rho^3)$ along this branch.

The orbit has least period $S/4$. Over $[0,S]$ the center coordinate is $\rho e^{i\nu s}+O(\rho^2)$, with the corresponding derivative estimate by (D). Its argument increases strictly, making exactly four turns by periodicity. At the first return to positive real phase, the state is another fixed point at time $S$ with the same $H$. Its positive amplitude must equal $\rho$ by uniqueness and strict monotonicity of $H(\rho)$. Its stable coordinate agrees by uniqueness of $W$. Therefore the segment repeats after one turn, and the leading profile in (F) follows by finite-time approximation and periodicity. The solution stays close to the positive equilibrium.

**Stability.** In real center coordinates and the fixed complement, write the derivative of the time-$S$ map at this fixed point in blocks $M,C,N,D$ (top row first). Smooth Taylor expansion as in (E) gives
$$
 \begin{aligned}
 (M-I)\xi &= 2S_0\Gamma\rho^2\operatorname{Re}\xi+O(\rho^3|\xi|),\\
 \|C\|&=O(\rho),\qquad \|N\|=O(\rho^2),\qquad \|D\|\le\rho_4<1.
 \end{aligned}
$$
For the first line the linear multiplier is $1-S_0\Gamma\rho^2+O(\rho^3)$ by the branch equation. The derivative of $A|A|^2$ at $\rho$ is $\rho^2(\xi+2\operatorname{Re}\xi)$. All quadratic coefficients in the pure center input vanish at $(P,S_0)$ for both components and hence are $O(\rho^2)$ along the branch. This proves the claimed orders, including the bound for $N$.

There is an invariant graph of a linear operator $V$ from the center plane to the complement, solving $N+DV=V(M+CV)$. Its derivative equation at zero uses the invertible operator $V\mapsto (D|_{\rho=0}-I)V$, so the implicit function theorem gives $V=O(\rho^2)$. In the graph coordinates the derivative is upper block triangular with diagonal blocks $M+CV$ and $D-VC$. The latter remains a strict contraction. The former has eigenvalue 1 from time translation along the periodic orbit. Its real trace gives the other eigenvalue $1-2S_0g\rho^2+O(\rho^3)$, strictly inside the unit disk.

For completeness take the section $\operatorname{Im}p_H=0$ near the initial state. The velocity is transverse by (D), so the return near time $S$ is smooth. Differentiating the return condition projects the derivative along the velocity onto the section. Its restriction there is conjugate to the quotient by the simple translation direction. Thus the section derivative has spectral radius less than one. A fixed power is a local contraction. Return times approach $S$ with summable errors, and finite-time continuous dependence between returns gives orbital asymptotic stability with a limiting phase. Nearby initial segments off the section reach it near time $S$ by the same transversality. Translating around the compact orbit extends the conclusion to a neighborhood of the orbit.


## 10. Scope and credit

The global step uses the full finite inequality arguments in the two linked notes. The local rate and generic asymptotic deductions need only the local equation and convergence. They do not use interval tests for the sign of the cubic term. The companion script `checks/audit_identities.py` verifies the polynomial identities over the rationals. A critical rate for the special exponent 20 and a nearby periodic branch were previously investigated by [woud420, candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e). The cone argument develops [candidate 5876](https://github.com/0thomas/left-to-solve-biology/commit/faee6a15d5a7c946b27ab39f4b0d28222e123b18) and the coefficient calculation builds on desk note 5885. The main Nicholson proof credits the earlier work on state bounds, frequency tests and finite lists. Offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

---

# Replaying the Nicholson proof and its checks

**[Candidate 6223](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2)** contains `README.md`, `run.py` and `claim.json`. The primary checker uses Python 3.12 and NumPy 2.2.6. A one-core, 2 GB, network-disabled run of the project's checker took 115 seconds and returned the exact claimed fraction. The program and proof in those three files are unchanged after publication. The deterministic summary is included below.

The computation verifies finite inequalities and the area of its own list. Sections 2–8 of the main proof give the argument using the published dynamical reduction. Section 9 gives a second deduction on whole trajectories. The analytical parts, including the applicability of the cited results, require review. The computations here are separate implementations by the candidate's author. They do not provide the outside sign-off required by the project.

## 1. Minimal replay

Run from the directory containing the three candidate files, with assertions enabled.

```sh
python3 -I run.py
```

The SHA-256 digests of the public files are

```text
337b5de9c3bbc693d72aa07d13afa23a0544c09366273744005979c11e9c7c9e  run.py
bd6092e4b68816adb91ae830cd2699cd689e8c68631aff729ab024410f1ec596  claim.json
1983c8ddf93d1c5d14da799690294619de1bab3780a921e6ce441e73e254409f  README.md
```

The extra `--boxes` switch emits the complete list. In those rows the coordinate denominators are $1000001^4$ horizontally and $10^{18}$ vertically. The four-integer rows, with single spaces and a final newline per row, have SHA-256 `cab4f62d99cddbf65683654490c528e988010be6b124c6c3629b3ea19e5513ac`. A digest only checks identity. Area, inclusion and separation are checked arithmetically.

## 2. Second calculations

These optional programs use python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.3.5. They are separate from the restricted primary environment. The source blocks at the end of this note specify their relative paths. Run the following in `smith`.

```sh
python3 checks/audit_caps.py run.py
python3 checks/audit_state.py run.py
python3 checks/audit_spectrum.py run.py
(cd ../mackey-glass/all-exponents && python3 -c 'from audit_all import spectrum; spectrum()')
python3 checks/audit_identities.py
python3 -I run.py --boxes | python3 checks/audit_rectangles.py
python3 checks/gap_area.py
python3 checks/regression.py
```

| Check | Input used | Result |
| --- | --- | --- |
| `audit_caps` | First three columns in the literal table | 2,000 gain intervals with a closed-form integral, at most 12 updates |
| `audit_state` | Literal integer coefficients only | All scalar tests and 1,815 terminal pair and triple boxes |
| `audit_spectrum` | The five multiplier coefficients | 149,014 terminal boxes, including 443 contact tests |
| `audit_all.spectrum` | Formula only | 52,974 terminal regions on a larger gain domain |
| `audit_identities` | Equations in the proof | Two square identities, Parseval factors, derivatives, contact, determinant, normal form and its signs |
| `audit_rectangles` | The emitted stream | All 1,000,000 rectangles, their exact sum and the coverage bound |
| `gap_area` | Definition of the gap and the claimed area | Two independent substitutions agree to over 30 decimal places |
| `regression` | The hash-checked candidate itself | 13 negative controls and separate checks of 120,001 exponential-table entries, 900 angle caps and further arguments |

**Excursion bounds.** In the notation of Section 3 of the candidate write $p=p_+$, $b=b_+$, $R=R_1$, $J=J^+$ and $d_*$ for the endpoint used in $J^+$. Integrate by parts on the changing segment of $Z$ and add its constant part to obtain
$$
 R\int_0^V J(Z(t))\,dt=J(p)-(1-RV)J(Z(V))+
 (b+Rp)\int_p^{Z(V)}\frac{J'(z)}{b+Rz}\,dz .
$$
A primitive in the last integral, with $k=b/R$, is
$$
 \frac{(1+\sigma d_* k)e^{-\sigma k}\operatorname{Ei}(\sigma(z+k))-d_*e^{\sigma z}}{R}.
$$
The second calculation uses real ball arithmetic and this formula in place of the 24-panel rule. All evaluation arguments of the real exponential integral have a fixed nonzero sign. The number of bands is doubled.

**State polynomials.** The FLINT check forms rational polynomials directly in the interpolation coordinate and three states. It uses the exponential series through degree 18 before multiplication by the affine factors, changing the last terms of the two Taylor approximations. The exponential error divided by $|u|^4$ for $|u|\le2$ is at most $2^{15}/(19!\,(1-2/20))$. Even after multiplication by 4 this is below $2\cdot10^{-12}$. The absolute bounds 16 for feedback and derivative remainder, and 18 for the combined fields, still hold by the same coefficient sums plus this error. The resulting replacement loss is below $2\cdot10^{-7}$ in units of the sum of fourth powers, by Section 11. The second version uses a guard of $10^{-5}$ throughout.

For a degree-$n$ polynomial the coefficient of index $k$ in the Bernstein basis is $\sum_{j\le k}a_j\binom{k}{j}/\binom{n}{j}$. Round each divided coefficient down and use the exact integer binomial matrix. All dropped small coefficients are charged to the constant. The sum of the absolute input coefficients plus $2^n$ bounds every partial sum even after rounding. This is checked before signed integer products. Both half-interval transforms use nonnegative weighted binomial matrices with each column summing to $2^n$. The integer right shifts round downward and a common positive scale does not affect a sign. Both pair anchors are checked, including the redundant one omitted in the main calculation.

**Frequency signs.** For $d\le3/5$ the second proof uses $s=\omega/\nu$ and $h=1-H/P$ with $0\le s\le5$ and $0\le h\le1$. This covers $0\le\omega\le4$ since $\nu\ge4/5$. The phase in $B$ is $\phi s(1-h)$ and $1+\cos(\omega\theta_0)=2\cos^2((\pi-\phi h)s/2)$. Arb power series differentiate this expression. The coefficient of order two is half the second derivative, which gives the same sign. At contact use the $h$ derivative on the hull with 0 and the second $s$ derivative on the hull with 1 at $h=0$. On other boxes use interval evaluation and first derivatives. Floating-point comparisons select a coordinate for subdivision only. The large-frequency test uses $\kappa\le2/\pi$. The high-$d$ routine reuses the second implementation of the common Mackey–Glass multiplier. It uses an angular subdivision and a modified switch between the two estimates.

## 3. Coverage and overlap

The primary coverage inequality needs only monotonicity and upper sums. As an additional measurement, `gap_area.py` integrates $T_c+\log L(c)$ in two variables, $c=1+x^2$ and $c=\cosh x$. The corresponding integrands in $x$ are
$$
 2\left(\frac{\pi-2\arctan(x/\sqrt{2+x^2})}{\sqrt{2+x^2}}+x\log L(1+x^2)\right)
$$
and
$$
 \pi-\arctan(\sinh x)+\sinh x\log L(\cosh x).
$$
Use $x=e^u$ from $2^{-112}$ up to $7$ or $\operatorname{arcosh}50$. All branches in the complex Arb quadrature propagate its analyticity flag, including the logarithms used for the arctangent. For $\epsilon=2^{-112}$ the omitted length in $c$ is at most $\epsilon^2$ and the area is at most $5\epsilon$. Positivity before the first rectangle follows from $L(c)\ge(c-1)/(c+1)$ and, for $0<x\le7/1000001^2$,
$$
 \tau_L(1+x^2)\le\log(3/x^2)<\frac{\pi}{2\sqrt3 x}\le T_{1+x^2}.
$$
The middle inequality follows by increasing $x\log(3/x^2)$ to the upper endpoint. The rest of the interval has a verified positive inner height on every span.

The area of the target gap for $1<c\le50$ is $1.937172226473526840271752117488267$ within $7\cdot10^{-34}$. The finite union in candidate 6223 covers approximately **99.9967982906578%** of this amount. No claim about this percentage is made for unbounded gain.

For overlap, take the three older files described in `../nicholson/CHECKS.md` and the earlier 48,000-rectangle stream. The comparison inputs for the earlier files are identified by hashes. Apply

```sh
python3 -I run.py --boxes | python3 -I checks/overlap.py \
    /path/to/TheBeems-1/run.py /path/to/w-boxes.log /path/to/r-boxes.log \
    ../nicholson/complete.log
```

The calculation uses exact common-denominator coordinates. It sweeps endpoints and merges vertical intervals, then independently computes the full inclusion-exclusion sum. The two integers agree. A few prior rectangles extend closer to the singular left endpoint than the first rectangle of candidate 6223. Those are included before starting the million-box sweep.

| Finite lists | Area, rounded |
| --- | ---: |
| TheBeems 3040, woud420 3456, rahmanyoonus 4801 | 1.309021303137 |
| Previous row with 0thomas 6165 | 1.382297107614 |
| 0thomas 6223 alone | 1.937110203849 |
| In 6223 outside the preceding four | 0.554815852286 |
| In the preceding four outside 6223 | 0.000002756051 |
| All five | 1.937112959900 |

The comparison concerns these lists exclusively. See `checks/overlap.log` for the full rational results.

## 4. Finding the witness table

`search/design.py` is an optional reconstruction with NumPy 2.3.5 and SciPy 1.17.0. The sample-based linear program minimizes a cost on the auxiliary coefficients while maximizing common slack. It adds violated constraints and searches for poorly resolved frequencies. It does not decide the truth of any inequality. Use a fresh copy of the script in a scratch directory with the path to the exact candidate.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 design.py /path/to/smith/run.py
```

The original grid extends to $d=0.7$. The proof uses only the first 31 nodes through $d=0.6$. The entire rounded table reproduced exactly, with SHA-256 `3e7726d9e4e7c082ba8ab0b6535f515d986d8d22917b6bed8bf7a24d11a4dcd2` for `table.txt`. Other optimizer versions may give different search results. The primary replay is independent of the optimizer.

The extra mathematical results appear in Sections 1–10 above. This note contains the analytical supplement and scripts in plain text.

---

# Replaying the first Nicholson calculation

[Candidate 6165](https://github.com/0thomas/left-to-solve-biology/tree/a76bfb9fb9d0dd6b4777b6bb278300bba076149a/evidence/nicholson-blowflies-smith-conjecture/0thomas-1) gives the earlier finite list and a uniform addition of $0.014/c$ to the published lower boundary. Its proof uses a different approach from [candidate 6223](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2). The two lists overlap. Their areas must not be added.

## Candidate files

Run `python3 -I run.py` for the normal offline replay with Python 3.12 and NumPy 2.2.6. To print the 48,000 rectangles as well, run `python3 -I run.py --boxes`. Save the latter output as `complete.log`. The interval in `claim.json` measures the exact area. The mathematical argument is in `README.md`.

For the additional checks, use python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.3.5. Run from `nicholson`. Leave assertions on. Several modules use sibling imports.

```sh
python3 checks/audit_bridge.py run.py complete.log
python3 checks/audit_low.py
python3 checks/audit_popov.py
```

* The bridge check reads the printed coordinates and the integer witnesses in the candidate. It propagates the initial caps with alternate quadrature and uses supporting tangents in the 1,190 amplitude cells. Its least separation exceeds 0.00178.
* The moderate-gain check re-establishes the 990 bands, with a further $10^{-7}$ in delay in this separate test.
* The Popov check uses symbolic algebra and Arb series. Its frequency comparisons are for the sector criterion described in the proof. The posted reviews of earlier authors have the narrower scope stated in their notes.

## Comparison with previous work

The following inputs are needed only to replay the prior-work comparisons. The code here does not execute the third-party source files. For third-party streams, use an isolated offline runner after reviewing the corresponding pinned source. Save the original `--boxes` standard output of the two indicated programs.

| Input | Exact source | SHA-256 of the source file |
| --- | --- | --- |
| TheBeems-1/run.py | [3040](https://github.com/TheBeems/left-to-solve-biology/blob/801fd8001a90c7ba364601d81f37026392860ab1/evidence/nicholson-blowflies-smith-conjecture/TheBeems-1/run.py) | `ffdca7b7f5671acb04a0386ea12cbec7c6f72258d9e4326d56fd7a6eb8c94839` |
| w-boxes.log | [3456](https://github.com/woud420/left-to-solve-biology/blob/1e0017aecdf7acfff09e44177ae92ed84229b459/evidence/nicholson-blowflies-smith-conjecture/woud420-1/run.py) | `55f29aa42442ed90b627a6705d06440d7b92a707561ebe0092f27fcd870a803a` |
| r-boxes.log | [4801](https://github.com/rahmanyoonus/left-to-solve-biology/blob/a38c2007a48540da7d0f001160b29f47e1021a70/evidence/nicholson-blowflies-smith-conjecture/rahmanyoonus-1/run.py) | `b2a73e15a01c9d197cf92ab30c95f3b7efe2d8a5518da382e58307648b951337` |

The four-coordinate records alone have SHA-256 `7e32b4eeef6f8d3e6e0bc0d321c77042b6fbcf11cf021ac69f3d967ac8a1a32a` for woud420 and `20fec51116183920e1e239d83ce0d700a6f4ec79c210141bca368831a35434ca` for rahmanyoonus. The sweep rejects an unexpected source or stream. The comparison uses explicit coordinates only.

```sh
python3 checks/audit_191.py /path/to/TheBeems-1/run.py
python3 checks/audit_boxes.py w /path/to/w-boxes.log
python3 checks/audit_boxes.py r /path/to/r-boxes.log
python3 checks/audit_outer.py /path/to/r-boxes.log
python3 -I checks/union_area.py /path/to/TheBeems-1/run.py \
    /path/to/w-boxes.log /path/to/r-boxes.log complete.log
```

The first three prior lists contain 2,187, 249,967 and 120,785 rectangles respectively. The union of those three has area about 1.309021303137. The additional area from 6165 is approximately 0.073275804477. The exact results in `checks/union_area.log` were obtained by both sweeping endpoints and inclusion-exclusion. The five-list comparison including 6223 is in `../smith/CHECKS.md`.

## Search scripts

The rounded witnesses are already in the primary checker. To reconstruct them, use a fresh working copy of the contents of `search`. SciPy 1.17.0, NumPy 2.3.5 and single-threaded BLAS reproduced the table. The optimizer may vary between platforms.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export LC_ALL=C
python3 mine.py
python3 extend.py
python3 extend0.py
cat proof/p* >table.txt
sha256sum table.txt
```

The result on this system was `0f2ae1a2fe42ed98e8e87546b454900f13444786bccfb9de3e81d702f32c31f3`. Numerical optimization is used only for discovery. The primary replay checks the resulting inequalities by directed integer arithmetic.

---

# Supplementary sources

Save the code blocks at the indicated paths relative to a fresh directory. In `smith` also save the three files from candidate 6223. In `nicholson` save the three from candidate 6165. The previous comparison uses three external inputs as specified in the guide. The primary replay needs none of these additional scripts.

The code blocks are verbatim except for the final newline at the end of a block. All checks should run with assertions enabled. Keep the optional search files separate from the three-file primary evidence. The two search methods are heuristic and their results are accepted only after integer verification.

## `smith/fullcheck.log`

```text
Excursion caps verified 1000 maximum rounds 15
Scalar nonlinear test on [0.6,1] 10 cells including subdivisions
Spectral bands for d >= 3/5 192 {0: 6499, 1: 1071, 2: 261, 3: 44851}
Frequency cells for d <= 3/5 85248 {'center': 80226, 'direct': 4309, 'contact': 360, 'high': 353}
Bernstein boxes for pairs and triples, including subdivisions 2460 maximum depth 8
Inside the Smith gap 1000000 rectangles. Coordinate denominators 1000004000006000004000001 1000000000000000000
SHA256 of rectangle records cab4f62d99cddbf65683654490c528e988010be6b124c6c3629b3ea19e5513ac
Lower area and upper envelope 242139744037726929776094995705588053769167/125000500000750000500000125000000000000000 15497935996922826172580120204073364965807/8000032000048000032000008000000000000000
{"interval": ["242139744037726929776094995705588053769167/125000500000750000500000125000000000000000", "242139744037726929776094995705588053769167/125000500000750000500000125000000000000000"]}
```

## `smith/checks/gap_area.log`

```text
Square substitution [1.937172226473526840271752117488267 +/- 6.24e-34]
Hyperbolic substitution [1.937172226473526840271752117488267 +/- 8.74e-34]
Intersected area on 1<c<=50 [1.937172226473526840271752117488267 +/- 6.24e-34]
Area inside the gap missed by the finite rectangles [6.2022624149468544018079517794e-5 +/- 8.16e-34]
Percent covered [99.9967982906578019671166148717431 +/- 5.88e-32]
```

## `smith/checks/overlap.log`

```text
Prior sliver before first Smith box 21408902578546112839098997826945768420584845565020536419663103967902244935381083099293159677337391926832320461/1000004000006000004000001000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 2.140881694314988725226E-11
Counts 2187 249967 120785 48000 1000000
Union of first three 654510651568268240215018033203036884114447932884775523316155363965735870585549756024113470940447/500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.309021303136536480430
Prior with 6165 65301833149164379445780687123368946213680417358859668382640187943513537179880106702483281189195471325747258309261/47241532076920681500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.382297107613638437734
Candidate 6223 242139744037726929776094995705588053769167/125000500000750000500000125000000000000000 approximately 1.937110203849377371728
Overlap with first three 10226752429790023765264581126549589426100188464151447185878593988053218555812636919607165379033159248832471407243120357/7812531250046875031250007812500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.309019074928969206391
Overlap with 6165 alone 81907196793215638327020920490990452231086972766998040893139/1038279583369943704706674717323402261993000000000000000000000 approximately 0.07888741925115148314970
Overlap with prior four 41834070787637800080986594929566336130920639274301966245608658050007439170282378015131686205792741586166629653691779932156685799850990231/30264227543384843455160963830731358121061585937500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.382294351562985575279
New beyond first three 4906981572567909345741356105049663934472749035848552814121406011946781444187363080392834620966840751167528592756879643/7812531250046875031250007812500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 0.6280911289204081653363
New beyond prior four 16791073198272355379733796405653173128336413953086251556857654449992560829717621984868313794207258413833370346308220067843314200149009769/30264227543384843455160963830731358121061585937500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 0.5548158522863917964484
First three plus 6223 968560090259147777942878554223362825395770898105681869614003112478717656180962522610099729750422860334574419811699237599/500002000003000002000000500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.937112432056944645766
All five 178667359681993858390590381011161785779121208300402760769210239506982307996695643966717243173741269160116462770595699196520239674568157377/92233836322696665768109604055562234273711500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.937112959900030234183
6223 above c=3.18 7113685743115727005472701198846279446889577/25000100000150000100000025000000000000000000 approximately 0.2845462915377556503089
Prior area missed by 6223 254201124813176966331227635662322337807988362477942646239506982307996695643966717243173741269160116462770595699196520239674568157377/92233836322696665768109604055562234273711500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 0.000002756050652862455053528
Fraction additional to prior four 16791073198272355379733796405653173128336413953086251556857654449992560829717621984868313794207258413833370346308220067843314200149009769/58625143985910155460720391335219509259257053227388217802466312500000000000000000000000000000000000000000000000000000000000000000000000000 approximately 0.2864141911925689565467
Sweep and direct inclusion-exclusion agree on the union of all five lists.
```

## `nicholson/checks/union_area.log`

```text
Input counts 2187 249967 120785 48000
Prior three 654510651568268240215018033203036884114447932884775523316155363965735870585549756024113470940447/500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.309021303136536480430
Candidate 6165 17462661659071789460166569241457/221360321731856907600000000000000 approximately 0.07888794849252635222515
Beyond c=3.18 4658843366337815985746827/72201776446800000000000000 approximately 0.06452532881612079834025
Overlap 99955655563436961208906240771/17810600599114923600000000000000 approximately 0.005612144015424394920762
Additional area 1384664507066872080438916362721/18896612830768272600000000000000 approximately 0.07327580447710195730439
All four 65301833149164379445780687123368946213680417358859668382640187943513537179880106702483281189195471325747258309261/47241532076920681500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 approximately 1.382297107613638437734
Fraction additional 113542489579483510595991141743122/122238631613502526221165984690199 approximately 0.9288592982493888091398
Sweep and inclusion-exclusion agree.
```

## `smith/checks/audit_caps.py`

```python
"""Independent Arb audit of the state range using the exact envelope integral.
The antiderivative uses the exponential integral Ei. No quadrature is shared
with the certified checker. Reads only the cap targets in the table.
"""

from pathlib import Path
from flint import arb as A, ctx
from collections import Counter
import ast, sys

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 186


def load(src):
    node = next(
        z
        for z in ast.parse(Path(src).read_text()).body
        if isinstance(z, ast.Assign) and z.targets[0].id == "ROWS"
    )
    data = [
        list(map(int, s.split()[:3]))
        for s in ast.literal_eval(node.value).strip().splitlines()
    ]
    assert len(data) == 31
    for i, ((a, u, v), (b, w, z)) in enumerate(zip(data, data[1:])):
        assert a == i * 20 and b == a + 20
        yield a, b, min(u, w), min(v, z)
    yield 600, 800, 1300, 1800
    yield 800, 850, 1200, 1800
    yield 850, 900, 1100, 1800
    yield 900, 1000, 1000, 1800


def H(d, x, sign):
    return sign * ((1 + d - sign * d * x) * (sign * x).exp() - (1 + d))


def primitive(d, z, b, R, sign):
    t = b / R
    return (
        (1 + sign * d * t) * (-sign * t).exp() * (sign * (z + t)).ei()
        - d * (sign * z).exp()
    ) / R


def shrink(r, R, V, theta, D0, D, sign):
    low, high = (r, R) if sign < 0 else (R, r)
    L, P = A(0), D
    for _ in range(35):
        q = (L + P) / 2
        if H(low, q, sign) > R * D0:
            P = q
        else:
            L = q
    b = H(high, D, sign)
    assert b > 0 and V * R < 1
    Z = D.min((P + V * b) / (1 - V * R))
    delta = primitive(high, Z, b, R, sign) - primitive(high, P, b, R, sign)
    integral = (
        H(high, P, sign) - (1 - V * R) * H(high, Z, sign) + (b + R * P) * delta
    ) / R
    assert integral > 0
    if not r.is_zero():
        L = A(0)
        for _ in range(35):
            q = (L + P) / 2
            if H(high, q, sign) < r * (integral - theta * q):
                L = q
            else:
                P = q
        integral -= theta * L
    return D0.min(integral).upper()


def test(a, target1, target2):
    # Smaller bands than the original calculation.
    r = A(a) / 2000
    R = A(a + 1) / 2000
    if a < 1800:
        P = (-R).acos() / (1 - R**2).sqrt()
        theta = (-P * R).exp()
        V = -(-P * r).expm1() / r if a else P
    else:
        theta = A(0)
        V = 1 / r
    m = (V * (1 + R)).upper()
    if R * m < 1:
        D = (V * H(r, m, 1)).upper()
    else:
        D = ((1 - theta) * ((1 / r).exp() - 1 - 1 / r)).upper()
        m = (V * H(R, D, -1)).upper()
    for i in range(61):
        if m < target1 and D < target2 and R * m < 1:
            return i
        assert H(R, m, 1) > 0
        m = shrink(r, R, V, theta, m, D, -1)
        assert m * R < 1
        D = shrink(r, R, V, theta, D, m, 1)
    raise ArithmeticError((a, m, D, target1, target2))


if __name__ == "__main__":
    counts = Counter()
    for a, b, u, v in load(sys.argv[1]):
        for j in range(2 * a, 2 * b):
            counts[test(j, A(u) / 1000, A(v) / 1000)] += 1
    assert sum(counts.values()) == 2000
    print(
        "All 2,000 cap intervals verified by exact integration",
        dict(sorted(counts.items())),
    )
```

## `smith/checks/audit_identities.py`

```python
"""Exact algebraic audit for candidate 6223 and the dynamics supplement.
Uses only SymPy. Neither the interval checker nor its data are imported.
"""

from sympy import (
    symbols,
    Rational,
    expand,
    cancel,
    I,
    re,
    im,
    exp,
    tanh,
    log,
    rem,
    factor,
    series,
    Poly,
    diff,
    cos,
    sin,
    sqrt,
)

if not __debug__:
    raise RuntimeError("Enable assertions.")

d, n, P, H, u, v, b, e, L, G, k, A, C, w, r, y, x, D, a, ell = symbols(
    "d nu P H u v b e L G k A C w r y x D alpha ell", real=True
)


def zero(z):
    assert expand(z.as_numer_denom()[0]) == 0, z


def unit(z):
    num = expand(z.as_numer_denom()[0])
    for part in [re(num), im(num)]:
        zero(rem(expand(part), n**2 + d**2 - 1, n))


def signs():
    p, q, U, V, g, z = symbols("p q U V g z", real=True)
    pu, pv = u - p, v - q
    pair = (
        u * pu
        + v * pv
        - (Rational(4, 3) - 2 * a) * (pu**2 + pv**2)
        - a * (pu - pv) ** 2
        + a * (u + v) ** 2
        - 2 * a * (u + v) * (pu + pv)
    )
    zero(pair - (u * pu + v * pv - Rational(4, 3) * (pu**2 + pv**2) + a * (p + q) ** 2))
    E = a * (p + q) ** 2 + b * (p**3 + q**3) + 9 * b**2 * (p**4 + q**4) / (8 * a)
    zero(
        E
        - a * (p + q + b * (p**2 - p * q + q**2) / (2 * a)) ** 2
        - b**2 * (p + q) ** 2 * (2 * (p**2 + q**2) + 5 * (p - q) ** 2) / (8 * a)
    )
    U = -d * u - q
    F = L * (ell * g**4 + p**4 / (4 * ell) - d**2 * u**2 * g**2)
    zero(
        F
        - 2 * d * L * u * g**2 * U
        + L * (q**4 - p**4) / (4 * ell)
        - L * g**2 * U**2
        - L * (2 * ell * g**2 - q**2) ** 2 / (4 * ell)
    )
    # General pair form, integrated over both translations.
    h, aa, bb = symbols("h aa bb", real=True)
    mm = aa**2 + bb**2
    mode = (
        2 * aa
        - 2 * k * mm
        - 2 * G * (1 - h) * mm
        + 2 * A * (1 + h)
        - 2 * C * (1 + h) * aa
    )
    Q = (
        (k + L * w**2 + G * (1 - h)) * mm
        + (C * (1 + h) - 1) * aa
        + D * w * bb
        - A * (1 + h)
    )
    zero(mode - 2 * L * w**2 * mm + 2 * Q - 2 * D * w * bb)
    special = Q.subs(
        {k: Rational(4, 3) - 2 * a, L: Rational(3, 8), G: a, A: a, C: 2 * a}
    )
    zero(
        special
        - (
            (Rational(4, 3) + Rational(3, 8) * w**2) * mm
            - aa
            + D * w * bb
            - a * (1 + h) * ((1 - aa) ** 2 + bb**2)
        )
    )
    print("Both nonlinear squares, pair identity and Parseval coefficients verified.")


def freq():
    p, t = symbols("p t", real=True)
    h = cos(t)
    X = 1 + d * cos(p) - w * sin(p)
    Y = d * sin(p) + w * cos(p)
    M = X**2 + Y**2
    aa = k + L * w * w + G * (1 - h)
    bb = C * (1 + h) - 1
    Q = aa * M + bb * X + D * w * Y - A * (1 + h)
    xx = 2 * aa * X + bb
    yy = 2 * aa * Y + D * w
    zero(diff(Q, w) - (2 * L * w * M + D * Y - xx * sin(p) + yy * cos(p)))
    zero(diff(Q, p) - (yy * (X - 1) - xx * Y))
    zero(diff(Q, t) - (G * M - C * X + A) * sin(t))
    zero(diff(Q, d) - xx * cos(p) - yy * sin(p))
    # First contact at (u,v)=(1,0) in the proof. phi=P*nu.
    B = 1 + (d + I * n * u) * exp(I * n * P * u)
    contact = lambda value: value.subs(u, 1).subs(exp(I * n * P), -d + I * n)
    unit(contact(B))
    unit(contact(diff(B, u)) + n**2 + I * n * (P + d))
    unit(contact(diff(B, u, 2)) - (-2 * n**2 * P * (-d + I * n) + n**2 * P**2))
    zero(n**2 - n**2 * (P + d) / (P + d))
    # |Z|^2 after rotating, with E=e0=1+x(r+i j), M=1+delta,
    # and 2 Re E = 1+M-x^2 (r^2+j^2).
    K, j, m = symbols("K j M", real=True)
    kk = 2 * K - 1
    delta = x * (2 * n + x)
    z0 = x / (2 * n + x)
    om = n + x
    real = (1 + m - x**2 * (r**2 + j**2)) / 2
    C0 = K - 1 + (K - a) * m
    Z2 = (
        (kk**2 + D**2 * om**2) * m
        + (a * m) ** 2
        - 2 * a * m * (kk * real + D * om * x * j)
    )
    rhs = (
        kk
        - a
        + (K - 1) ** 2 * delta / (1 + delta)
        - a * kk * z0 * (r * r + j * j)
        + a * D * (1 + z0) * j
        - D**2
        - n**2 * D**2 / delta
    )
    zero((C0**2 - Z2 - m * delta * rhs).subs(m, 1 + delta))
    print("Four partial derivatives, critical contact and determinant verified.")


def dynamics():
    Z = -d - I * n
    delta = d + 2 * I * n + Z**2
    unit(delta * delta.conjugate() - (1 + d) ** 2 * (5 - 4 * d))
    unit(re(-I * n * (d + I * n) * (1 + P * (d - I * n))) - n * n)
    b0 = 2 * b / (1 + d)
    b2 = b * Z**2 / delta
    j, ac, ab, minus, chi, bar = symbols("j ac ab minus chi bar")
    first = ac * j + ab / j
    second = b0 * ac * ab + b2 * ac**2 * j**2 + minus * ab**2 / j**2 - chi * j - bar / j
    forcing = expand(2 * b * first * second + e * first**3)
    zero(expand(first**2).coeff(j, 1))
    zero(forcing.coeff(j, 1) - ac**2 * ab * (2 * b * (b0 + b2) + 3 * e))
    print(
        "Second harmonic denominator, eigenvalue derivative and resonant term verified."
    )
    t = symbols("t")
    for name, T, B, E, X, Y, cs, ds in [
        (
            "Nicholson",
            1 + d - (1 + d + d * u) * exp(-u),
            (1 - d) / 2,
            (2 * d - 1) / 6,
            6 - 19 * d + 27 * d**2 - 10 * d**3 - 2 * d**4,
            (1 - d) ** 3,
            [6, 5, 6, 11, 2],
            [14, 25, 33, 51, 39, 6],
        ),
        (
            "Mackey-Glass",
            tanh(log(1 + d * u) / d),
            d / 2,
            (1 - d**2) / 3,
            10 + 2 * d - 7 * d**2 - 8 * d**3 + 6 * d**4,
            d**2 * (1 - d),
            [10, 42, 59, 24, 3],
            [30, 156, 299, 241, 81, 9],
        ),
    ]:
        zero(series(u - T, u, 0, 4).removeO() - B * u**2 - E * u**3)
        gamma = (Z * (2 * b * (b0 + b2) + 3 * e) / (1 - P * Z)).subs({b: B, e: E})
        target = (
            -(P + d + I * n)
            * (X + 2 * I * n * Y)
            / (2 * (1 + d) * (5 - 4 * d) * (1 + 2 * P * d + P**2))
        )
        unit(gamma - target)
        for coeff, Q in [(cs, X), (ds, 3 * X - 4 * (1 - d * d) * Y)]:
            p = cancel((1 + t) ** (len(coeff) - 1) * Q.subs(d, t / (1 + t)))
            assert Poly(p, t).all_coeffs()[::-1] == coeff and min(coeff) > 0
        print(
            name,
            "Taylor expansion and complex Gamma verified. Positive numerator lists",
            cs,
            ds,
        )
    # Transform the normalized expression back to the original amplitude and time.
    val = 1000 * target.subs({d: Rational(1, 10), n: sqrt(99) / 10, P: 10 * H})
    zero(
        val
        + 3
        * (8287 + 843550 * H + I * sqrt(99) * (8437 + 150 * H))
        / (253 * (1 + 2 * H + 100 * H**2))
    )
    print("The n=20 result agrees symbolically with the unscaled calculation.")


if __name__ == "__main__":
    signs()
    freq()
    dynamics()
```

## `smith/checks/audit_rectangles.py`

```python
"""Read the actual --boxes stream. The original source is neither read nor imported."""

import sys
import json
from hashlib import sha256
from fractions import Fraction
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 220
n = 10**6 + 1
G = n**4
D = 10**18
z = G + 49
c = A(z) / G


def boundaries(c):
    return (
        -(c * ((c * c + c) / (c * c + 1)).log()).log(),
        (-1 / c).acos() / (c**2 - 1).sqrt(),
    )


lower, upper = boundaries(c)
loss = 2 * A.pi() * (A(49) / (2 * G)).sqrt()
exact = 0
lines = 0
digest = sha256()
eps = A(1) / D
for raw in sys.stdin.buffer:
    if raw[:1].isdigit():
        a, b, v, w = map(int, raw.split())
        lines += 1
        assert a == z and b == G + 49 * (lines + 1) ** 4 and b > a and 0 < v < w
        ell, h = boundaries(A(b) / G)
        assert lower < A(v) / D < lower + 3 * eps
        assert h - 3 * eps < A(w) / D < h
        assert ell < lower and h < upper
        exact += (b - a) * (w - v)
        loss += A(b - a) / G * (upper - ell - A(w - v) / D)
        lower, upper = ell, h
        z = b
        digest.update(raw)
    elif raw.startswith(b"{"):
        claimed = [Fraction(x) for x in json.loads(raw)["interval"]]
assert lines == 1000000 and z == 50 * G
q = Fraction(exact, G * D)
assert claimed == [q, q]
assert (
    digest.hexdigest()
    == "cab4f62d99cddbf65683654490c528e988010be6b124c6c3629b3ea19e5513ac"
)
assert A(exact) / (G * D) > 9999 * loss
print("Direct Arb check of the four sides of", lines, "rectangles passed.")
print("Exact area", q)
print("Upper estimate for uncovered area at 1<c<=50", loss)
print("Upper bound on omitted fraction < 1/10000.")
```

## `smith/checks/audit_spectrum.py`

```python
"""Verify the second frequency multiplier independently using Arb jets.
New variables s = omega/q, h = 1 - H/P, and gain d. No manual derivatives.
See audit_all.spectrum in the all-exponents package for the first multiplier.
"""

from flint import arb as A, arb_series as S, ctx
from collections import Counter
import ast, sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 106
ctx.cap = 3
pi = A.pi()


def coefficients(src):
    node = next(
        z
        for z in ast.parse(Path(src).read_text()).body
        if isinstance(z, ast.Assign) and z.targets[0].id == "ROWS"
    )
    data = [
        list(map(int, s.split()))
        for s in ast.literal_eval(node.value).strip().splitlines()
    ]
    assert len(data) == 31
    for j, r in enumerate(data):
        assert r[0] == 20 * j and len(r) == 56
        yield [A(i) / 10**10 for i in r[3:8]]


def verify(j, lo, hi):
    def coeff(d):
        t = 50 * d - j
        return [v + t * (w - v) for v, w in zip(lo, hi)]

    def val(d, s, h):
        k, l, g, a, c = coeff(d)
        phi = (-d).acos()
        q = (1 - d * d).sqrt()
        ang = phi * s * (1 - h)
        w = q * s
        r = 1 + d * ang.cos() - w * ang.sin()
        b = d * ang.sin() + w * ang.cos()
        z = 2 * ((pi - phi * h) * s / 2).cos() ** 2
        return (
            (k + l * w**2 + g * (2 - z)) * (r * r + b * b)
            - r
            + w * q / (phi + d * q) * b
            + z * (c * r - a)
        )

    def diff(pt, i, order=1):
        params = list(pt)
        params[i] = S([params[i], 1])
        return val(*params)[order]

    cnt = Counter()

    def check(edges, dep=0):
        pt = [a.union(b) for a, b in edges]
        d, s, h = pt
        if val(*pt) > 0:
            cnt["range"] += 1
            return
        if abs(s - 1) < A(1) / 5 and h < A(1) / 4:
            if (
                diff([d, s, h.union(A(0))], 2) > 0
                and diff([d, s.union(A(1)), A(0)], 1, 2) > 0
            ):
                cnt["contact"] += 1
                return
        loss = []
        point = []
        for i, (l, r) in enumerate(edges):
            t = diff(pt, i)
            if t > 0:
                point.append(l)
                loss.append(A(0))
            elif t < 0:
                point.append(r)
                loss.append(A(0))
            else:
                point.append((l + r) / 2)
                loss.append(t.abs_upper() * (r - l) / 2)
        value = val(*point)
        if value > sum(loss):
            cnt["derivatives"] += 1
            return
        assert not value < 0 and dep < 60, (j, dep, edges, loss, value)
        i = max(range(3), key=lambda i: float(loss[i]))
        if loss[i].is_zero():
            i = max(range(3), key=lambda i: float(edges[i][1] - edges[i][0]))
        l, r = edges[i]
        m = (l + r) / 2
        for e in ((l, m), (m, r)):
            check(edges[:i] + [e] + edges[i + 1 :], dep + 1)

    p, q = A(j) / 50, A(j + 1) / 50
    d = p.union(q)
    k, l, g, a, c = coeff(d)
    f = (1 - d * d).sqrt()
    assert f > A(79) / 100 and 5 * (1 - q * q).sqrt() > A(3999) / 1000
    # The coarser triangle inequality kappa <= 2/pi works for this range.
    assert l > 0 and g > 0 and a > 0 and c > 0
    assert k + 16 * l > ((2 * c - 1).abs_upper().max(A(1)) + 8 / pi) / 3 + 2 * a / 9
    for x in range(5):
        check([(p, q), (A(x), A(x + 1)), (A(0), A(1))])
    print("Band", j, sum(cnt.values()), dict(cnt), flush=True)
    return cnt


if __name__ == "__main__":
    pts = list(coefficients(sys.argv[1]))
    total = Counter()
    for j in map(int, sys.argv[2:]) if len(sys.argv) > 2 else range(30):
        total.update(verify(j, pts[j], pts[j + 1]))
    print("Total", dict(total), sum(total.values()))
```

## `smith/checks/audit_state.py`

```python
"""Independent FLINT polynomial audit of the state inequalities.

Read only the literal rational coefficients in ROWS, then build each polynomial
in Q[l,u,v,w]. Use a different exponential approximation and larger guards.
Use binomial matrices for powers, then weighted integer binomial matrices for
bisection. No checker module is imported.
"""

from pathlib import Path
import ast, sys, itertools, functools, math
from collections import Counter
import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx = fmpq_mpoly_ctx.get(("l", "u", "v", "w"))
l, u, v, w = ctx.gens()


def read(path):
    hits = []
    for node in ast.parse(Path(path).read_text()).body:
        if (
            isinstance(node, ast.Assign)
            and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id == "ROWS"
        ):
            hits.append(node.value.value)
    assert len(hits) == 1
    r = [tuple(map(int, s.split())) for s in hits[0].splitlines() if s.strip()]
    assert len(r) == 31 and [a[0] for a in r] == list(range(0, 601, 20))
    assert all(len(a) == 56 and max(map(abs, a[8:])) <= 2 * 10**10 for a in r)
    return r


def exponential(z):
    p = 1
    for j in range(18, 0, -1):
        p = 1 - z * p * Q(1, j)
    return p


def functions(d):
    def f(z):
        return 1 + d - (1 + d + d * z) * exponential(z)

    def g(z):
        return 1 - (1 + d * z) * exponential(z)

    def r(z):
        return z - f(z)

    return f, g, r


def form(a, b):
    d = (a[0] * (1 - l) + b[0] * l) * Q(1, 1000)
    pars = [(i * (1 - l) + j * l) * Q(1, 10**10) for i, j in zip(a[3:], b[3:])]
    k, L, G, A, C = pars[:5]
    assert a[6] > 0 and b[6] > 0
    f, g, r = functions(d)

    def D(z):
        return sum(pars[5 + i] * z ** (i + 4) for i in range(4))

    def field(z, x, h, start):
        ans = 0
        for deg in (4, 5, 6, 7):
            for i in range(h, deg + 1 - h):
                ans += pars[start] * z**i * x ** (deg - i)
                start += 1
        assert start == (27 if h else 53)
        return ans

    F = field(u, v, 1, 9)
    W = lambda z, x: field(z, x, 0, 27)
    U = d * u + f(v)
    V = d * v + f(w)
    margin = Q(1, 100000)
    tr = (
        D(u)
        + W(u, v)
        - W(v, w)
        - U * F.derivative(1)
        - V * F.derivative(2)
        - L * (g(u) * U) ** 2
        - margin * (u**4 + v**4 + w**4)
    )
    B = lambda z: z * r(z) - k * r(z) ** 2 - D(z) - margin * z**4
    pair = (
        B(u)
        + B(v)
        + A * (u + v) ** 2
        - C * (u + v) * (r(u) + r(v))
        - G * (r(u) - r(v)) ** 2
    )
    cubic = (1 - d) * Q(1, 2) * ((1 - C) * (u * u + v * v) - u * v)
    residual = pair - (u + v) * (A * (u + v) + cubic)
    comp = 4 * A * residual - cubic * cubic
    return pair, comp, tr


def small(lo, hi, den):
    d = (lo * (1 - l) + hi * l) * Q(1, 1000)
    f, g, r = functions(d)
    t = f(u)
    b = (1 - d) * Q(1, 2)
    a = Q(5, den)
    p = (
        u * r(u)
        - Q(4, 3) * r(u) ** 2
        - Q(3, 8) * (a * g(u) ** 4 + Q(1, 4) / a * t**4 - d * d * (u * g(u)) ** 2)
    )
    return d * (p - b * t**3) - Q(3, 4) * b * b * t**4 - Q(1, 100000) * u**4


@functools.lru_cache(None)
def convert(n):
    ns = np.array(
        [
            [math.comb(k, j) if j <= k else 0 for k in range(n + 1)]
            for j in range(n + 1)
        ],
        dtype=np.int64,
    )
    return ns, ns[:, -1, None]


def bern(A, i):
    a = np.moveaxis(A, i, -1)
    n = a.shape[-1] - 1
    assert 0 < n < 55
    mat, scale = convert(n)
    rows = np.ascontiguousarray(a).reshape(-1, n + 1)
    # Exact upper bound for any partial sum prior to the int64 matrix product.
    assert int(max(abs(int(rows.min())), abs(int(rows.max())))) * (n + 1) < 2**62
    peak = int(abs(rows).sum(axis=1).max())
    assert peak + 2**n < 2**62
    coefs = (rows // scale.T) @ mat
    return np.moveaxis(coefs.reshape(a.shape), -1, i)


def fitted(p, edges, power):
    dim = len(edges)
    items = []
    radius = 0
    bits = 50
    for ex, val in p.terms():
        a, *ex = map(int, ex)
        assert not any(ex[dim:]) and sum(ex) >= power
        ex = tuple(ex[:dim])
        n = sum(ex)
        x = int(val.p) * (1 << bits)
        for t, r in zip(edges, ex):
            x *= t**r
        x //= int(val.q) * 1000**n
        # The total of removed terms is charged against the constant.
        if abs(x) < 2**9:
            radius += abs(x)
        else:
            items.append((a, ex, n - power, x))
    assert radius < 2**34
    return items, radius


def patch(p, axis):
    seq, loss = p
    groups = Counter()
    for a, ex, n, x in seq:
        key = (a, n) + tuple(v for j, v in enumerate(ex) if j != axis)
        groups[key] += x
    shape = tuple(max(z) + 1 for z in zip(*groups))
    groups[(0,) * len(shape)] -= loss
    arr = np.zeros(shape, dtype=np.int64)
    for k, v0 in groups.items():
        assert abs(v0) < 2**62
        arr[k] = v0
    for i in reversed(range(arr.ndim)):
        arr = bern(arr, i)
    return arr


@functools.lru_cache(None)
def split_table(n):
    a = np.zeros((n + 1, n + 1), dtype=np.int64)
    for k in range(n + 1):
        for j in range(k + 1):
            a[j, k] = math.comb(k, j) * 2 ** (n - k)
    return a


def divide(a, i):
    X = np.moveaxis(a, i, -1)
    n = X.shape[-1] - 1
    H = split_table(n)
    peak = max(abs(int(X.min())), abs(int(X.max())))
    sh = max(0, peak.bit_length() + n - 61)
    Y = X >> sh
    assert max(abs(int(Y.min())), abs(int(Y.max()))) * 2**n < 2**62
    # Can rescale by any positive integer on a whole subdomain.
    shift = max(n - sh, 0)
    return tuple(np.moveaxis((Y @ mat) >> shift, -1, i) for mat in (H, H[::-1, ::-1]))


def proof(arrays, depth=0):
    if any(A.min() > 0 for A in arrays):
        return 1
    assert depth < 62
    a = arrays[0]
    idx = np.unravel_index(a.argmin(), a.shape)
    cols = []
    for i, j in enumerate(idx):
        if j == 0 or j + 1 == a.shape[i]:
            continue
        row = a[idx[:i] + (slice(None),) + idx[i + 1 :]]
        cols.append((int(row[j - 1]) + int(row[j + 1]) - 2 * int(row[j]), i))
    if not cols:
        raise ArithmeticError((depth, idx, a.min(), a.shape))
    i = max(cols)[1]
    return sum(
        proof(parts, depth + 1) for parts in zip(*(divide(z, i) for z in arrays))
    )


def check_pair(a, b):
    m = -min(a[1], b[1])
    M = min(a[2], b[2])
    p, q, t = form(a, b)
    total = 0
    for sg in itertools.product((m, M), repeat=2):
        ps = [fitted(p, sg, 2), fitted(q, sg, 4)]
        for anchor in range(2):
            total += proof([patch(poly, anchor) for poly in ps])
    for sg in itertools.product((m, M), repeat=3):
        data = fitted(t, sg, 4)
        for anchor in range(3):
            total += proof([patch(data, anchor)])
    print("Band", a[0], b[0], "verified", total, "subboxes", flush=True)
    return total


def high():
    for a, b, r, den in [
        (600, 700, 1300, 2),
        (700, 800, 1300, 4),
        (800, 850, 1200, 4),
        (850, 900, 1100, 4),
        (900, 1000, 1000, 4),
    ]:
        p = small(a, b, den)
        for s in (-r, 1800):
            proof([patch(fitted(p, (s,), 4), 0)])
    print("All scalar tests verified.", flush=True)


if __name__ == "__main__":
    rows = read(sys.argv[1])
    if len(sys.argv) > 2:
        i = int(sys.argv[2])
        check_pair(*rows[i : i + 2])
    else:
        high()
        print(
            "Combined verified boxes", sum(check_pair(*p) for p in zip(rows, rows[1:]))
        )
```

## `smith/checks/gap_area.py`

```python
"""Two rigorous estimates for the Smith gap area on 1<c<=50.

The published interval refers to the finite union only. This extra calculation
uses Arb quadrature after two separate regularizing substitutions.
"""

import json
from pathlib import Path
from fractions import Fraction
from flint import acb, arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 260
i = acb(0, 1)
pi = arb.pi()
eps = arb(2) ** -112


def arctan(z, analytic):
    return ((1 + i * z).log(analytic=analytic) - (1 - i * z).log(analytic=analytic)) / (
        2 * i
    )


def logL(c, m, analytic):
    # m=c-1. Forward both analyticity flags to handle branch cuts.
    return (c * (1 + m / (c * c + 1)).log(analytic=analytic)).log(analytic=analytic)


def square(u, analytic):
    x = u.exp()
    m = x * x
    v = (2 + m).sqrt(analytic=analytic)
    phi = pi - 2 * arctan(x / v, analytic)
    return 2 * x * (phi / v + x * logL(1 + m, m, analytic))


def hyperbolic(u, analytic):
    x = u.exp()
    c = x.cosh()
    v = x.sinh()
    return x * (
        pi - arctan(v, analytic) + v * logL(c, 2 * (x / 2).sinh() ** 2, analytic)
    )


def certified(func, last):
    # integrate x=exp(u) on [eps,last]. 0<=c-1<=eps^2 on the omitted part.
    vals = []
    grid = [
        eps,
        arb(2) ** -64,
        arb(2) ** -32,
        arb(2) ** -16,
        arb(2) ** -8,
        arb(1) / 8,
        arb(1),
        last,
    ]
    for a, b in zip(grid, grid[1:]):
        v = acb.integral(
            func, a.log(), b.log(), abs_tol=arb(2) ** -140, rel_tol=arb(2) ** -140
        )
        assert v.is_finite() and v.imag.contains(0)
        vals.append(v.real)
    total = sum(vals) + arb(0).union(5 * eps)
    assert total.rad() < arb(10) ** -31
    return total


def main():
    q1 = certified(square, arb(7))
    q2 = certified(hyperbolic, arb(50).acosh())
    assert q1.overlaps(q2)
    total = q1.intersection(q2)
    a, b = map(
        Fraction,
        json.loads((Path(__file__).resolve().parents[1] / "claim.json").read_text())[
            "interval"
        ],
    )
    assert a == b
    area = arb(a.numerator) / a.denominator
    ratio = area / total
    assert 1 > ratio > arb(9999) / 10000
    print("Square substitution", q1)
    print("Hyperbolic substitution", q2)
    print("Intersected area on 1<c<=50", total)
    print("Area inside the gap missed by the finite rectangles", total - area)
    print("Percent covered", 100 * ratio)


if __name__ == "__main__":
    main()
```

## `smith/checks/overlap.py`

```python
"""Exact union of candidate 6223 with the four named finite lists.

In the complete package, pass TheBeems run.py followed by the --boxes
streams for woud420, rahmanyoonus, and 0thomas-1. Read the --boxes output
of candidate 6223 from stdin. Never run any third-party source.
"""

import sys, math, json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "nicholson" / "checks"))
from union_area import load, length, show, inclusion, area

if not __debug__:
    raise RuntimeError("Enable assertions.")
G = 1000001**4
D = 10**18


def main():
    groups, dx, dy = load(*sys.argv[1:])
    expected = inclusion(groups)
    expected3 = inclusion(groups[:3])
    X = math.lcm(dx, G)
    Y = math.lcm(dy, D)
    x0 = X // dx
    y0 = Y // dy
    events = []
    for group, g in enumerate(groups):
        for j, (a, b, l, h) in enumerate(g):
            key = (group, j)
            events.append((a * x0, 1, key, l * y0, h * y0))
            events.append((b * x0, -1, key, l * y0, h * y0))
    events.sort()
    part, prior, prior3, inter, inter3, tail, old1 = 0, 0, 0, 0, 0, 0, 0
    active = {}
    ix = 0
    edge = 159 * X // 50
    assert 50 * edge == 159 * X
    full = []
    count = 0
    digest = sha256()
    prev = (G + 49) * (X // G)
    # Earlier lists can start closer to c=1 than candidate 6223.
    x = events[0][0]
    while x < prev:
        while ix < len(events) and events[ix][0] == x:
            _, op, k, l, h = events[ix]
            if op == 1:
                assert k not in active
                active[k] = (l, h)
            else:
                assert active.pop(k) == (l, h)
            ix += 1
        right = min(prev, events[ix][0]) if ix < len(events) else prev
        assert right > x
        prior += (right - x) * length(active.values())
        prior3 += (right - x) * length(
            val for key, val in active.items() if key[0] != 3
        )
        x = right
    show("Prior sliver before first Smith box", Q(prior, X * Y))
    for raw in sys.stdin.buffer:
        if not raw[:1].isdigit():
            if raw[:1] == b"{":
                claim = [Q(s) for s in json.loads(raw)["interval"]]
            continue
        count += 1
        digest.update(raw)
        a, b, v, w = map(int, raw.split())
        a *= X // G
        b *= X // G
        v *= Y // D
        w *= Y // D
        assert prev == a < b and 0 < v < w
        prev = b
        full.append((a, b, v, w))
        part += (w - v) * (b - a)
        if b > edge:
            tail += (w - v) * (b - max(a, edge))
        while a < b:
            while ix < len(events) and events[ix][0] == a:
                _, op, k, l, h = events[ix]
                if op == 1:
                    assert k not in active
                    active[k] = (l, h)
                else:
                    assert active.pop(k) == (l, h)
                ix += 1
            right = min(b, events[ix][0]) if ix < len(events) else b
            assert a < right
            if active:
                prior += (right - a) * length(active.values())
                only3 = [val for key, val in active.items() if key[0] != 3]
                prior3 += (right - a) * length(only3)

                def overlap(values):
                    return (right - a) * length(
                        (max(v, l), min(w, h)) for l, h in values if h > v and l < w
                    )

                inter += overlap(active.values())
                inter3 += overlap(only3)
                old1 += overlap([val for key, val in active.items() if key[0] == 3])
            a = right
    assert count == 1000000 and prev == 50 * X
    assert (
        digest.hexdigest()
        == "cab4f62d99cddbf65683654490c528e988010be6b124c6c3629b3ea19e5513ac"
    )
    assert all(t[0] == prev and t[1] == -1 for t in events[ix:])
    for _, _, k, l, h in events[ix:]:
        assert active.pop(k) == (l, h)
    assert not active and prior == expected * x0 * y0 and prior3 == expected3 * x0 * y0
    assert 0 < inter3 <= inter <= prior and 0 < old1 <= area(groups[3]) * x0 * y0
    den = X * Y
    assert claim == [Q(part, den)] * 2
    print("Counts", *[len(g) for g in groups], count)
    for name, value in [
        ("Union of first three", prior3),
        ("Prior with 6165", prior),
        ("Candidate 6223", part),
        ("Overlap with first three", inter3),
        ("Overlap with 6165 alone", old1),
        ("Overlap with prior four", inter),
        ("New beyond first three", part - inter3),
        ("New beyond prior four", part - inter),
        ("First three plus 6223", prior3 + part - inter3),
        ("All five", prior + part - inter),
        ("6223 above c=3.18", tail),
        ("Prior area missed by 6223", prior - inter),
    ]:
        show(name, Q(value, den))
    show("Fraction additional to prior four", Q(part - inter, part))
    # A separate inclusion-exclusion computation intersects horizontally
    # ordered lists directly, without any active event structure.
    del events
    common = tuple(
        [(x0 * a, x0 * b, y0 * l, y0 * h) for a, b, l, h in group] for group in groups
    )
    assert inclusion(common + (full,)) == prior + part - inter
    print("Sweep and direct inclusion-exclusion agree on the union of all five lists.")


if __name__ == "__main__":
    main()
```

## `smith/checks/regression.py`

```python
"""Targeted regression and negative controls for the published checker.

Unlike the independently written checks, this test imports the candidate,
only when its SHA256 agrees with the published commit. Keep assertions on.
"""

from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
import hashlib, sys, subprocess
from random import Random
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
sys.dont_write_bytecode = True
ctx.prec = 512
base = Path(__file__).resolve().parents[1]
src = base / "run.py"
digest = "337b5de9c3bbc693d72aa07d13afa23a0544c09366273744005979c11e9c7c9e"
assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
spec = spec_from_file_location("published", src)
r = module_from_spec(spec)
spec.loader.exec_module(r)
B = r.B


def bad(name, fn):
    try:
        fn()
    except (
        AssertionError,
        ArithmeticError,
        ValueError,
        RuntimeError,
        StopIteration,
    ) as err:
        print("Rejected", name, type(err).__name__)
        return
    raise AssertionError("Unexpected success: " + name)


def arithmetic():
    # Compare every element of all three power tables with a separate Arb exponential.
    count = 0
    for tab, step in [(r.TAB0, 1), (r.TAB1, 10**4), (r.TAB2, 10**8)]:
        for i, (l, h) in enumerate(tab):
            if i == 0:
                assert l == h == r.E
            else:
                y = (A(step * i) / B).exp() * r.E
                assert l < y < h, (step, i, l, y, h)
            count += 1
    print("All", count, "exponential-table entries enclosed.")
    gen = Random(882)
    for _ in range(6000):
        m = gen.randrange(-9 * B, 9 * B)
        x = A(m) / B
        l, h = r.expo(m)
        assert l < x.exp() * B < h
        y = r.Box(m, m)
        for f in (r.trig, r.sincos):
            s, c = f(y)
            assert s.lo < x.sin() * B < s.hi and c.lo < x.cos() * B < c.hi
    print("6000 combined exponentials and both trigonometric routines checked.")
    for j in range(1, 901):
        v = A(j) / 1000
        assert A(r.upper_P(j * B // 1000)) / B > (-v).acos() / (1 - v**2).sqrt()
    print("All 900 upper-angle caps independently checked.")
    # Candidate floor calculations at the transition of its arctangent formula.
    grid = 1000001**4
    for a in [grid + 1, 50 * grid] + [5 * grid // 3 + i for i in range(-9, 10)]:
        c = A(a) / grid
        for f, val in [
            (r.hopf, (-1 / c).acos() / (c**2 - 1).sqrt()),
            (r.tauL, -(c * ((c * c + c) / (c * c + 1)).log()).log()),
        ]:
            l, h = f(a, grid)
            assert l < val * r.GEOM < h, (
                f.__name__,
                a - grid,
                val * r.GEOM - l,
                h - val * r.GEOM,
            )
    print("Near-endpoint and branch-change boundary evaluations checked.")


def negative():
    rows = [list(map(int, l.split())) for l in r.ROWS.strip().splitlines()]

    def mutate(i, x):
        p = rows[0].copy()
        p[i] = x
        return p

    test = subprocess.run(
        [sys.executable, "-I", "-O", str(src)], capture_output=True, timeout=10
    )
    assert test.returncode != 0 and b"Enable assertions" in test.stderr
    print("Rejected disabled assertions.")

    def bad_rows(text):
        original = r.ROWS
        try:
            r.ROWS = text
            r.main()
        finally:
            r.ROWS = original

    bad(
        "missing coefficient row",
        lambda: bad_rows("\n".join(r.ROWS.strip().splitlines()[:-1])),
    )
    bad(
        "reversed parameter nodes",
        lambda: bad_rows("\n".join(r.ROWS.strip().splitlines()[::-1])),
    )
    bad("unattainable state bounds", lambda: r.trap_cap(0, 1, 1))
    bad(
        "negative multiplier on the first band",
        lambda: r.Freq(mutate(5, -1), rows[1]).run(),
    )
    bad("zero pair-square coefficient", lambda: r.nonlinear(mutate(6, 0), rows[1]))
    bad("negative derivative coefficient", lambda: r.nonlinear(mutate(4, -1), rows[1]))
    bad("missing final monomial", lambda: r.nonlinear(rows[0][:-1], rows[1]))
    bad("wrong sign on quartic D", lambda: r.poly_test(mutate(8, -rows[0][8]), rows[1]))
    bad(
        "pair test with excessive k",
        lambda: r.poly_test(mutate(3, 5 * 10**10), rows[1]),
    )
    bad("negative endpoint in Bernstein form", lambda: check_bern())
    bad(
        "oversized Bernstein operand",
        lambda: r.to_bernstein(r.np.array([2**61, 1], dtype=r.np.int64), 0),
    )
    bad("undersampled geometry", lambda: r.geometry(2))
    print("All negative controls passed.")


def check_bern():
    assert r.certify(r.np.array([-1, 11, 45], dtype=r.np.int64))


if __name__ == "__main__":
    negative()
    arithmetic()
```

## `mackey-glass/all-exponents/audit_all.py`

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

## `nicholson/checks/audit_191.py`

```python
"""Independent check for the finite result in #3040 / PR 191.
Reads only the literal rational tables in run.py. No code is executed from the file.
"""

import sys, ast, math
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter
from audit_outer import A, ctx, gain, step, delay

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 220


def ball(x):
    return A(x.numerator) / x.denominator


def data(path):
    out = {}
    for s in ast.parse(Path(path).read_text()).body:
        if (
            isinstance(s, ast.Assign)
            and isinstance(s.value, ast.Constant)
            and isinstance(s.value.value, str)
            and len(s.value.value) > 1000
        ):
            s0 = s.value.value.strip()
            k = s.targets[0].id
            out[k] = [tuple(map(F, line.split())) for line in s0.splitlines()]
            if k == "EXTENSION_ROWS":
                assert (
                    sha256(s0.encode()).hexdigest()
                    == "97b11e6b041f89465f1861669d51367984ac396ecf01fe853ac2b9dea7433a1e"
                )
    return out["BOX_DATA"], out["EXTENSION_ROWS"], out["REFERENCE_DATA"]


def area(rows):
    return sum((b - a) * (d - c) for a, b, c, d, *_ in rows)


def geometry(old, ext, ref):
    assert (len(old), len(ext), len(ref)) == (1337, 850, 45)
    # Pairwise intersection test by x-start sweep. No union routine needed.
    for group in (old + ext, ext + ref, ref):
        active = []
        for a, b, c, d, *_ in sorted(group):
            assert b > a > 1 and d > c > 0
            active = [(e, f, g) for e, f, g in active if e > a]
            for e, f, g in active:
                assert d <= f or c >= g, (a, b, c, d, e, f, g)
            active.append((b, c, d))
    assert area(old + ext) == F("1.27951698077629911945421")
    assert area(ext) == F("0.00372559957834769230421")
    overlaps = sum(
        max(0, min(b, h) - max(a, g)) * max(0, min(d, j) - max(c, i))
        for a, b, c, d, *_ in old
        for g, h, i, j in ref
    )
    assert area(old + ext + ref) - overlaps == F("1.27976843318722947372421")
    print("All areas and disjointness checks passed.")


def sector(C, m, k):
    assert 1 < C < 2
    if C + 3 * (C - 1) ** 2 / (8 * (2 - C)) < k:
        return True
    # z -> H(z)/z = integral_0^1 (C-z*t)exp(z*t) dt is strictly concave.
    # A proposal from a float bisection. The actual tangent is checked in Arb.
    l, h = 0.0, float(m)
    c = float(C)
    for _ in range(50):
        z = (l + h) / 2
        if z * (c - z) * math.exp(z) > (1 + c - z) * math.exp(z) - (1 + c):
            l = z
        else:
            h = z
    z = A(h)
    assert z > 0
    v = gain(C, z, 1) / z
    slope = ((C - z) * z.exp() - v) / z
    return v + (-slope * z).max(slope * (m - z)) < k


def test(row):
    c, C, l, h, k = map(ball, row[:5])
    assert c > 1 and c < C and C < 2 and k > C
    assert (-l).exp() < c * ((c * c + c) / (1 + c * c)).log()
    # Stronger upper test than local stability, using our all-gain Popov lemma.
    assert h < delay(k), ("delay", row[:5])
    t = (-h).exp()
    M = ((1 - t) * (C.exp() - 1 - C)).upper()
    m = ((1 - t) * gain(C, M, -1)).upper()
    assert m > 0 and M > 0
    # Try the crude sector first. When necessary apply the integrated envelope
    # from the #4801 audit instead of using any inverse map from the candidate.
    for n in range(121):
        if 1 + c > m and gain(c, m, 1) > 0 and sector(C, m, k):
            return n
        assert m < c, (c, C, m)
        m = step(c, C, t, m, M, -1)
        M = step(c, C, t, M, m, 1)
    raise ArithmeticError(row)


if __name__ == "__main__":
    old, new, ref = data(sys.argv[1])
    geometry(old, new, ref)
    counts = Counter(test(r) for r in old + new)
    print("All 2187 trap/sector/Popov/gap checks passed", dict(sorted(counts.items())))
```

## `nicholson/checks/audit_boxes.py`

```python
"""Independent check of the emitted Nicholson rectangles from #3456 and #4801.
Run on the text output of python3 -I run.py --boxes for each pinned candidate.
Uses python-flint 0.9.0. No imports from either candidate.
"""

from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import sys
import json
from flint import arb as A, ctx

ctx.prec = 420
if not __debug__:
    raise RuntimeError("Enable assertions.")


def rows(path):
    for line in Path(path).read_bytes().splitlines():
        if line and 48 <= line[0] <= 57:
            a, b, l, h = map(int, line.split())
            yield a, b, l, h


def delay(k):
    return (-1 / k).acos() / (k * k - 1).sqrt()


def audit(name, path):
    w = name == "w"
    D = 10 ** (44 if w else 48)
    N = 249967 if w else 120785
    upper = 1731 * D // 1000 if w else 318 * D // 100
    count, area, prev, inner, after = 0, 0, D, 0, 0
    digest = sha256()
    for i, (a, b, lo, hi) in enumerate(rows(path), 2):
        assert D < a < b <= upper and prev <= a and D // 2 < lo < hi
        if prev > D:
            assert a == prev
        prev = b
        left, right = A(a) / D, A(b) / D
        # Direct transcendental tests with Arb. L(c) is increasing.
        assert (A(-lo) / D).exp() < left * (
            (left * left + left) / (1 + left * left)
        ).log(), (i, "lower")
        if w or 100 * b <= 158 * D:
            inner += 1
            u0 = (
                (127 * D * i**4) // (125 * 250000**4)
                if w
                else (818 * D * i**5) // (1000 * 120000**5)
            )
            u = A(u0) / D
            contact = u * u / (u + (-u).exp() - 1) - 1
            k = (contact - u) * u.exp()
            assert contact > right and contact - 1 < u < contact and k > contact, (
                i,
                "sector",
            )
        else:
            k = right
        assert A(hi) / D < delay(k), (i, "upper")
        count += 1
        area += (b - a) * (hi - lo)
        if 1000 * a >= 1772 * D:
            after += (b - a) * (hi - lo)
        digest.update(f"{a} {b} {lo} {hi}\n".encode())
    assert count == N and inner == (249967 if w else 119985)
    area = Fraction(area, D * D)
    endpoints = json.loads(Path(path).read_bytes().splitlines()[-1])["interval"]
    assert [Fraction(x) for x in endpoints] == [area, area]
    if w:
        assert (
            digest.hexdigest()
            == "7e32b4eeef6f8d3e6e0bc0d321c77042b6fbcf11cf021ac69f3d967ac8a1a32a"
        )
    if not w:
        assert Fraction(after, D * D) == Fraction("0.012612265")
    print(
        name,
        count,
        "gap rectangles,",
        inner,
        "tangencies, full strict checks. Area",
        area,
    )
    print("SHA256, coordinate rows only", digest.hexdigest())


if __name__ == "__main__":
    audit(*sys.argv[1:])
```

## `nicholson/checks/audit_bridge.py`

```python
"""Independent Arb audit of the finite Nicholson bridge.
Reads only the literal weight table from the supplied source and the actual
--boxes output. No code is imported from the submitted run.py.
See the companion audit_popov.py for the all-gain frequency proof.
"""

import ast, sys, json, math
from fractions import Fraction as F
from pathlib import Path
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 128


def arb(v):
    if isinstance(v, F):
        return A(v.numerator) / v.denominator
    return A(v)


def G(a, r, x):
    if a.is_zero():
        return x
    v = a * x
    return ((1 + r) * (v.exp() - 1) - r * v * v.exp()) / a


def beta(a, r):
    return 1 + 2 * (1 - r) * a / 3 + 11 * a * a / 50


def params(j):
    r, R = F(j, 100), F(j + 1, 100)
    s = F(1496, 1000) + 4 * r / 5 + 2 * r * r / 5
    S = F(1514, 1000) + 4 * R / 5 + 2 * R * R / 5 + r / 25
    return r, R, s, S


def phase(j):
    return tuple(map(arb, params(j)))


def read(path):
    for obj in ast.parse(Path(path).read_text()).body:
        if (
            isinstance(obj, ast.Assign)
            and isinstance(obj.targets[0], ast.Name)
            and obj.targets[0].id == "ROWS"
        ):
            for line in obj.value.value.strip().splitlines():
                j, sgn, l, h, *w = map(int, line.split())
                assert 1 <= len(w) <= 64
                yield j, sgn, l, h, w + [0] * (64 - len(w))
            return
    raise ValueError("table not found")


def samples(sign, r, R, s, S, l, h):
    H, L = beta(h, r), beta(l, R)
    assert h * H < 1 and R * (1 + h) < 1
    up = S * (R + G(h, r, A(1)))
    down = S * (R * H - G(l, R, -H))
    D = up.max(down)
    A2 = S * (R + h.exp()) * D
    A3 = S * ((R + h.exp()) * A2 + h * h.exp() * D * D)
    if sign == 1:
        lower = upper = A(1)
        p, q = 0.0, 1.0
        for _ in range(38):
            t = (p + q) / 2
            if G(h, r, A(-t)) < -R:
                q = t
            else:
                p = t
        assert G(h, r, A(-q)) < -R
        P, Q = A(-q), -r
    else:
        lower, upper = -H, -L
        Q = R * H
        P = r * L / (1 - r * h * Q) / (h * Q).exp()
    vals = []
    for i in range(81):
        t = A(i) / 16
        lo = (-H).max(lower - down * t).max(lower - A2 * t * t / 2)
        hi = A(1).min(upper + up * t).min(upper + A2 * t * t / 2)
        if i >= 16:
            lo, hi = lo.max(P - down * (t - 1)), hi.min(Q + up * (t - 1))
        else:
            lo, hi = lo.max(P + up * (t - 1)), hi.min(Q - down * (t - 1))
        vals.append((lo, hi))
    return vals, A3


def scalar(X, Y, lo, hi, l, h, r):
    # For Y<0, use one supporting tangent, not discrete chords with remainders.
    if Y.contains(0):
        return (X * lo).max(X * hi) + 10 * abs(Y)
    if Y > 0:
        return (X * lo + Y * G(h, r, lo)).max(X * hi + Y * G(h, r, hi))
    assert Y < 0
    if l.is_zero():
        return ((X + Y) * lo).max((X + Y) * hi)
    # Choose the tangent by floating point only. Verify it by interval arithmetic.
    left, right = float(lo), float(hi)
    c, d, f, g = map(float, (l, r, X, Y))
    for _ in range(20):
        x = (left + right) * 0.5
        if f + g * (1 - c * d * x) * math.exp(c * x) > 0:
            left = x
        else:
            right = x
    x = A((left + right) / 2)
    assert abs(x) < 2 and l * abs(x) < 1, (x, l, lo, hi)
    slope = X + Y * (1 - r * l * x) * (l * x).exp()
    return X * x + Y * G(l, r, x) + (slope * (lo - x)).max(slope * (hi - x))


def separation(row):
    j, sign, a, b, w = row
    l, h = A(a) / 10000, A(b) / 10000
    r, R, s, S = phase(j)
    intervals, d3 = samples(sign, r, R, s, S, l, h)
    best = A(1)
    for t in (s, S):
        for p in (r, R):
            # Expand each residual into arrays by adding its four contributions.
            xs, ys = [A(0) for _ in intervals], [A(0) for _ in intervals]
            value = sum(abs(f) for f in w) * d3 / (12 * 16**3)
            for i, f in enumerate(w):
                xs[i] -= f * (1 + t * p / 32)
                xs[i + 1] += f * (1 - t * p / 32)
                ys[i + 16] -= f * t / 32
                ys[i + 17] -= f * t / 32
            for x, y, (lo, hi) in zip(xs, ys, intervals):
                value += scalar(x, y, lo, hi, l, h, p)
            best = best.min(-value / 100000)
    assert best > A(1) / 1000, (j, sign, a, b, best)
    return best


def check_faces(src):
    marks = {(j, k): 0 for j in range(50) for k in [-1, 1]}
    margin = A(1)
    cnt = 0
    for row in read(src):
        j, k, a, b, _ = row
        assert a == marks[j, k] and a < b
        marks[j, k] = b
        margin = margin.min(separation(row))
        cnt += 1
    assert cnt == 1190 and set(marks.values()) == {6000}
    print(
        "All",
        cnt,
        "amplitude cells pass, minimum independent separation",
        margin,
        flush=True,
    )


def signed(u, p, z):
    return u * G(A(1), p, u * z)


def tighten(r, R, S, d, D, sign):
    # Independent quadrature with no clipping cut; a direct right-endpoint sum.
    P, L = D, A(0)
    t = (-S * R).exp()
    V = (1 - (-S * r).exp()) / r if not r.is_zero() else S
    lo, hi = (r, R) if sign < 0 else (R, r)
    for _ in range(28):
        x = (P + L) / 2
        if signed(sign, lo, x) > R * d:
            P = x
        else:
            L = x
    b = signed(sign, hi, D)
    assert b > 0 and V * R < 1
    total = A(0)
    n = 256
    for j in range(1, n + 1):
        v = V * j / n
        z = D.min((P + b * v) / (1 - R * v))
        total += signed(sign, hi, z)
    bound = V * total / n
    if not r.is_zero():
        L = A(0)
        for _ in range(28):
            x = (P + L) / 2
            if signed(sign, hi, x) < r * (bound - t * x):
                L = x
            else:
                P = x
        bound -= t * L
    assert bound > 0
    return d.min(bound).upper()


def check_trap():
    worst = 0
    for j in range(50):
        r, R, s, S = phase(j)
        V = (1 - (-S * r).exp()) / r if j else S
        m = (1 + R) * V
        assert m * R < 1
        d = V * G(A(1), r, m)
        for n in range(1, 111):
            m = tighten(r, R, S, m, d, -1)
            d = tighten(r, R, S, d, m, 1)
            if m < A(3) / 5 and d < (A(3) / 5) * beta(A(3) / 5, R):
                worst = max(n, worst)
                break
        else:
            raise ArithmeticError((j, m, d))
    print(
        "All 50 initial bounds verified by alternate quadrature, at most",
        worst,
        "rounds.",
        flush=True,
    )


def gap(x):
    return -(((1 + x) / (1 + x * x)).log() / x).log()


def check_geometry(log):
    area = F(0)
    count = 0
    cur = F(50)
    minw = A(1)
    for line in Path(log).read_text().splitlines():
        if line[0].isdigit():
            a, b, l, h = map(F, line.split())
            assert b == cur and a < b and 0 < l < h
            j = count // 1000 + 2
            r, R, s, S = params(j)
            x, y = 1 / b, 1 / a
            assert r <= x < y <= R and l >= s * y and h <= S * x
            X, Y = arb(x), arb(y)
            assert gap(Y) < arb(l) and gap(X) > arb(s * y)
            assert arb(h) < X * (-X).acos() / (1 - X**2).sqrt()
            minw = minw.min(arb(S) - gap(Y) / X)
            cur = a
            count += 1
            area += (b - a) * (h - l)
    want = F("17462661659071789460166569241457/221360321731856907600000000000000")
    assert cur == 2 and area == want and count == 48000
    assert minw > A(7) / 500
    print(
        "Exact area",
        area,
        "all 48,000 rectangles verified. Minimum scaled gain exceeds",
        minw,
        flush=True,
    )


if __name__ == "__main__":
    check_geometry(sys.argv[2])
    check_trap()
    check_faces(sys.argv[1])
```

## `nicholson/checks/audit_low.py`

```python
"""Independent test of the 990 moderate-gain slabs with alternate integration."""

from audit_outer import A, ctx, gain, delay, step
from audit_bridge import gap

ctx.prec = 168
if not __debug__:
    raise RuntimeError("Enable assertions.")


def maximum(C, m):
    p = A(0)
    q = m
    for _ in range(56):
        z = (p + q) / 2
        if z * (C - z) * z.exp() > gain(C, z, 1):
            p = z
        else:
            q = z
    z = q
    y = gain(C, z, 1) / z
    yp = ((C - z) * z.exp() - y) / z
    return y + (-z * yp).max((m - z) * yp)


worst = 0
for j in range(1010, 2000):
    c = A(j) / 1000
    C = A(j + 1) / 1000
    # Extra margin exceeds roundoff in the endpoint proposals.
    tau = gap(1 / c) + (A(7) / 500) / c + A(1) / 10000000
    t = (-tau).exp()
    d = (1 - t) * (C.exp() - C - 1)
    m = (1 - t) * gain(C, d, -1)
    for it in range(121):
        if gain(c, m, 1) > 0 and 1 + c > m and tau < delay(maximum(C, m)):
            worst = max(worst, it)
            break
        assert m < c, (j, m, c)
        m = step(c, C, t, m, d, -1)
        d = step(c, C, t, d, m, 1)
    else:
        raise ArithmeticError((j, m, d))
print(
    "All 990 moderate gain slabs verified with an extra 1e-7 of delay, maximum rounds",
    worst,
)
```

## `nicholson/checks/audit_outer.py`

```python
"""Independent exact-integration audit of the outer rectangles of candidate #4801.
Use python-flint 0.9.0. Transcendentals, including Ei and W_{-1}, use Arb balls.
The floats propose a split. They participate in no acceptance test.
"""

import math
import sys
from flint import arb as A, ctx
from audit_boxes import rows, delay
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 154


def gain(c, z, s):
    return s * ((1 + c - s * z) * (s * z).exp() - (1 + c))


def primitive(c, z, b, s):
    # Derivative (c-s*z)*exp(s*z)/(z+b).
    return (c + s * b) * (-s * b).exp() * (s * (z + b)).ei() - (s * z).exp()


def step(c, C, t, current, donor, s):
    # H_s(z)=s[(K-s*z)exp(s*z)-K] on the increasing branch.
    if s == 1:
        assert donor < c
    b = gain(C, donor, s)
    assert b > 0
    if gain(c, donor, s) > current:
        inv = s * (1 + c + (-(1 + c + s * current) * (-1 - c).exp()).lambertw(-1))
        cap = inv.upper().min(donor).upper()
        # Verify the cap by a forward reevaluation or use a slight enlargement.
        if not gain(c, cap, s) > current:
            cap = (inv + A(1) / 2**110).upper().min(donor).upper()
        assert cap >= donor or gain(c, cap, s) > current
    else:
        cap = donor
    Z = donor.min((cap + b) / t - b)
    assert 0 < cap <= donor and Z > 0 and (s == -1 or Z < c)
    # Integration by parts with z=(cap+b)/r-b, plus the clipped constant part.
    I = (
        gain(C, cap, s)
        - t * gain(C, Z, s)
        + (cap + b) * (primitive(C, Z, b, s) - primitive(C, cap, b, s))
    )
    assert I > 0
    # Proposal only. Certify the resulting min-max bound with balls.
    l, h = 0.0, float(cap)
    k = 1 + float(C)
    T, J = float(t), float(I)
    for _ in range(32):
        p = (l + h) / 2
        if s * ((k - s * p) * math.exp(s * p) - k) + T * p > J:
            h = p
        else:
            l = p
    p = A(h).min(cap).upper()
    assert 0 <= p <= cap
    bound = gain(C, p, s).max(I - t * p)
    assert bound > 0
    return current.min(bound).upper()


def prove(c, C, hi, rounds=180):
    t = (-hi).exp()
    M = ((1 - t) * (C.exp() - 1 - C)).upper()
    m = ((1 - t) * gain(C, M, -1)).upper()
    assert m > 0 and M > 0 and m < c
    for i in range(1, rounds + 1):
        m = step(c, C, t, m, M, -1)
        M = step(c, C, t, M, m, 1)
        if i % 2 == 0:
            k = gain(C, m, 1) / m
            if (C - m) * m.exp() > k > C and delay(k) > hi:
                return i, m, M, k
    raise ArithmeticError((c, C, hi, m, M, k, delay(k)))


if __name__ == "__main__":
    D = 10**48
    stats = Counter()
    for a, b, lo, hi in rows(sys.argv[1]):
        if 100 * a < 158 * D:
            continue
        i, m, M, k = prove(A(a) / D, A(b) / D, A(hi) / D)
        stats[i] += 1
    assert sum(stats.values()) == 800
    print("All 800 H-sector bounds and Popov tops independently verified.")
    print("Iteration counts", dict(sorted(stats.items())))
```

## `nicholson/checks/audit_popov.py`

```python
"""Independent Popov frequency proof for all h>1. Requires SymPy and python-flint 0.9.0."""

from flint import arb as A, arb_series as S, ctx
from collections import Counter
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 106
ctx.cap = 3
pi = A.pi()
cnt = Counter()


def symbolic():
    s, d, b = sp.symbols("s d b", positive=True)
    u = sp.Symbol("u", real=True)
    R = s / (b + s * d)
    p = (
        d**2
        + (s * u) ** 2
        + (d + R * (s * u) ** 2) * sp.cos(b * u)
        - R * b * u * sp.sin(b * u)
    )
    w = s * u / d
    r = R * d
    target = d * (
        d * (1 + w * w) + (1 + r * w * w) * sp.cos(b * u) + (r - 1) * w * sp.sin(b * u)
    )
    # Verify both the input-output expansion and the double zero at u=1.
    assert sp.cancel(p - target) == 0
    for t in (p, sp.diff(p, u)):
        a = t.subs(u, 1).subs({sp.sin(b): s, sp.cos(b): -d})
        assert (
            sp.cancel(a)
            .as_numer_denom()[0]
            .as_poly(s)
            .rem(sp.Poly(s * s + d * d - 1, s))
            .is_zero
        )


def cell(l, h, x, y, mode, dep=0):
    a = l.union(h) * pi / 2
    b = pi - a
    s = a.sin()
    d = a.cos()
    rho = s / (b + s * d)
    t = x.union(y)
    if mode:
        v = S([t, 1])
        # Formal differentiation, not an explicit expression for P''.
        p = (
            d * d
            + (s * v) ** 2
            + (d + rho * (s * v) ** 2) * (b * v).cos()
            - rho * b * v * (b * v).sin()
        )
        ok = p[2] > 0
    else:
        co = (b * t).cos()
        # At d=t=0 the scaled form vanishes. For a finite h, d=1/h>0.
        const = d * d + d * co
        factor = s * s * (1 + rho * co) - b * b * rho * (b * t).sinc()
        ok = const + t * t * factor > 0 or (co > 0 and factor > 0)
    if ok:
        cnt[mode] += 1
        return
    if dep >= 36:
        raise ValueError((l, h, x, y, mode))
    if h - l > y - x:
        m = (l + h) / 2
        cell(l, m, x, y, mode, dep + 1)
        cell(m, h, x, y, mode, dep + 1)
    else:
        m = (x + y) / 2
        cell(l, h, x, m, mode, dep + 1)
        cell(l, h, m, y, mode, dep + 1)


if __name__ == "__main__":
    symbolic()
    # rho <= 2/pi. The transfer modulus suffices beyond 27/20.
    assert (1 - 4 / pi**2) * (A(27) / 20) ** 2 > 1
    cell(A(0), A(1), A(0), A(87) / 100, 0)
    cell(A(0), A(1), A(87) / 100, A(27) / 20, 1)
    print(
        "All-gain Popov: double contact, direct sign and formal second derivative verified",
        dict(cnt),
    )
```

## `nicholson/checks/union_area.py`

```python
"""Exact overlap comparison for four Nicholson certificates.

Usage: python3 -I union_area.py THEBEEMS_RUN_PY W_BOXES R_BOXES N_BOXES
The three box files are original --boxes outputs. No candidate code is executed.
The reported areas measure only these particular finite lists.
"""

import ast
import sys
import math
from decimal import Decimal, localcontext
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from bisect import bisect_right
from itertools import chain, combinations

if not __debug__:
    raise RuntimeError("Enable assertions.")


def rows(path):
    with open(path, "rb") as f:
        for line in f:
            if line[:1].isdigit():
                yield line.decode("ascii").split()


def beam(path):
    src = Path(path).read_bytes()
    assert (
        sha256(src).hexdigest()
        == "ffdca7b7f5671acb04a0386ea12cbec7c6f72258d9e4326d56fd7a6eb8c94839"
    )
    names = {"BOX_DATA", "EXTENSION_ROWS"}
    vals = []
    for node in ast.parse(src).body:
        if (
            isinstance(node, ast.Assign)
            and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id in names
        ):
            names.remove(node.targets[0].id)
            vals.extend(
                tuple(map(Q, line.split()[:4]))
                for line in node.value.value.strip().splitlines()
            )
    assert not names and len(vals) == 2187
    return vals


def scale(rect, dx, dy):
    return tuple(
        x.numerator * (d // x.denominator) for x, d in zip(rect, (dx, dx, dy, dy))
    )


def big(path, units, n, dx, dy, expected):
    assert dx % units == dy % units == 0
    mx, my = dx // units, dy // units
    boxes = []
    digest = sha256()
    for row in rows(path):
        a, b, l, h = map(int, row)
        digest.update(f"{a} {b} {l} {h}\n".encode())
        boxes.append((a * mx, b * mx, l * my, h * my))
    assert len(boxes) == n and digest.hexdigest() == expected
    return boxes


def load(a, b, c, d):
    old = beam(a)
    new = [tuple(map(Q, line)) for line in rows(d)]
    assert len(new) == 48000
    dx = dy = 10**48
    for x, y, l, h in old + new:
        dx = math.lcm(dx, x.denominator, y.denominator)
        dy = math.lcm(dy, l.denominator, h.denominator)
    groups = (
        sorted(scale(v, dx, dy) for v in old),
        big(
            b,
            10**44,
            249967,
            dx,
            dy,
            "7e32b4eeef6f8d3e6e0bc0d321c77042b6fbcf11cf021ac69f3d967ac8a1a32a",
        ),
        big(
            c,
            10**48,
            120785,
            dx,
            dy,
            "20fec51116183920e1e239d83ce0d700a6f4ec79c210141bca368831a35434ca",
        ),
        sorted(scale(v, dx, dy) for v in new),
    )
    for k, g in enumerate(groups):
        assert all(dx < x < y and 0 < l < h for x, y, l, h in g)
        if k:
            assert all(i[1] == j[0] for i, j in zip(g, g[1:]))
    assert max(r[1] for g in groups[:3] for r in g) * 50 == 159 * dx
    return groups, dx, dy


def area(g):
    return sum((b - a) * (h - l) for a, b, l, h in g)


def intersect(left, right):
    # The right input is a single horizontally ordered, disjoint list.
    ends = [r[1] for r in right]
    for a, b, l, h in left:
        k = bisect_right(ends, a)
        while k < len(right) and right[k][0] < b:
            x, y, m, n = right[k]
            if m < h and l < n:
                yield max(a, x), min(b, y), max(l, m), min(h, n)
            k += 1


def inclusion(groups):
    # Within each group the interiors are disjoint, checked separately by the sweep.
    total = 0
    for size in range(1, len(groups) + 1):
        for first, *rest in combinations(groups, size):
            boxes = first
            for other in rest:
                boxes = intersect(boxes, other)
            total += (-1) ** (size - 1) * area(boxes)
    return total


def length(intervals):
    total = high = 0
    for l, h in sorted(intervals):
        total += max(0, h - max(l, high))
        high = max(h, high)
    return total


def sweep(groups):
    # Unrelated method: sweep all boundaries, merge vertical intervals on each slab.
    events = []
    for k, g in enumerate(groups):
        for i, (a, b, l, h) in enumerate(g):
            events.append((a, 1, k, i, l, h))
            events.append((b, -1, k, i, l, h))
    active = [{} for _ in groups]
    prev = sm = base = 0
    for x, op, k, i, l, h in sorted(events):
        if x > prev:
            col = [sorted(group.values()) for group in active]
            for intervals in col:
                assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))
            base += (x - prev) * length(chain(*col[:3]))
            sm += (x - prev) * length(chain(*col))
            prev = x
        if op == 1:
            assert i not in active[k]
            active[k][i] = (l, h)
        else:
            assert active[k].pop(i) == (l, h)
    assert not any(active)
    return base, sm


def show(label, q):
    with localcontext() as ctx:
        ctx.prec = 22
        print(label, q, "approximately", Decimal(q.numerator) / Decimal(q.denominator))


def main():
    groups, dx, dy = load(*sys.argv[1:])
    denominator = dx * dy
    print("Input counts", *[len(g) for g in groups])
    original, combined = sweep(groups)
    assert inclusion(groups[:3]) == original and inclusion(groups) == combined
    new = area(groups[-1])
    assert Q(new, denominator) == Q(
        17462661659071789460166569241457, 221360321731856907600000000000000
    )
    assert dx % 50 == 0
    edge = 159 * dx // 50
    outer = sum(max(0, b - max(a, edge)) * (h - l) for a, b, l, h in groups[-1])
    extra = combined - original
    assert 0 < outer <= extra <= new
    for name, value in [
        ("Prior three", original),
        ("Candidate 6165", new),
        ("Beyond c=3.18", outer),
        ("Overlap", new - extra),
        ("Additional area", extra),
        ("All four", combined),
    ]:
        show(name, Q(value, denominator))
    show("Fraction additional", Q(extra, new))
    print("Sweep and inclusion-exclusion agree.")


if __name__ == "__main__":
    main()
```

## `smith/search/design.py`

```python
"""Optional discovery script for the rational witnesses in run.py.

The linear program proposes coefficients. Its floating-point output has no
role in the exact proof until the rounded integer table has passed run.py.
Run with BLAS threads set to one for reproducibility.
"""

from pathlib import Path
import ast, sys
from math import acos, sqrt, pi, exp, expm1, ceil
from multiprocessing import Pool
import numpy as np
from scipy.optimize import linprog, minimize


def frequencies(d, Hmin=0, tight=False, mode=1):
    q = sqrt(1 - d * d)
    P = acos(-d) / q
    A = pi / q - P
    k = 1 / (P + d)
    freqs = np.unique(
        np.r_[
            np.arange(0.0, 4, 0.01),
            np.arange(4, 12, 0.1),
            q * np.array([0, 1, 1.005, 0.995, 2, 3, 4, 5]),
        ]
    )
    Hs = P + (Hmin - P) * np.linspace(0, 1, 23) ** 2
    if tight:
        Hs = Hs[:1]
    w, h = np.meshgrid(freqs, Hs)
    w = w.flatten()
    h = h.flatten()
    B = 1 + (d + 1j * w) * np.exp(1j * w * h)
    b = B.real
    m = abs(B) ** 2
    t = (A + h) * w
    a = 1 + np.cos(t)
    e = 1 - np.cos(t)
    rhs = b - k * w * B.imag
    nz = abs(B) > 1e-8
    # K, L, gamma, alpha, cross, quarter, third, square derivative shift
    mat = np.stack(
        [
            m,
            m * w * w,
            e * m,
            -a,
            a * b,
            (1 - np.cos(t / 2)) * m,
            (1 - np.cos(t / 3)) * m,
            e * m * w * w,
        ],
        axis=1,
    )
    return mat[nz], rhs[nz]


def feedback(d, x):
    return -(1 + d) * np.expm1(-x) - d * x * np.exp(-x)


def res(d, x):
    return x - feedback(d, x)


def D(d, x):
    return 1 - (1 + d * x) * np.exp(-x)


def H(r, z, sign):
    q = sign * z
    return sign * ((1 + r) * np.expm1(q) - r * q * np.exp(q))


def cap(r, t=None, n=180, N=512):
    P = acos(-r) / sqrt(1 - r * r) if r < 1 else 1e6
    S = P if t is None else t
    V = -expm1(-S * r) / r if r else S
    theta = exp(-S * r)
    m = V * (1 + r)
    if r == 0 or m * r < 1:
        D = V * H(r, m, 1)
    else:
        D = (1 - theta) * (exp(1 / r) - 1 / r - 1)
        m = V * H(r, D, -1)
    if H(r, m, 1) <= 0:
        return (m, D, 0)

    def update(d, D, sign):
        l = 0
        p = D

        def g(z):
            return H(r, z, sign)

        for _ in range(34):
            x = (l + p) / 2
            if g(x) > r * d:
                p = x
            else:
                l = x
        b = g(D)
        cut = min(V, (D - p) / (b + D * r))
        x = np.linspace(0, cut, N + 1)[1:]
        I = (V - cut) * b + cut * np.mean(g(np.minimum(D, (p + b * x) / (1 - r * x))))
        l = 0
        z = p
        for _ in range(34):
            a = (l + z) / 2
            if g(a) >= r * (I - theta * a):
                z = a
            else:
                l = a
        return min(d, I - theta * l)

    for i in range(n):
        old = m
        m = update(m, D, -1)
        if m * r >= 1:
            return m, D, -10
        D = update(D, m, 1)
        if old - m < 1e-10:
            break
    return m, D, i


def triples(u, m, M, n=11):
    q = np.linspace(-m, M, n)
    t = np.unique(np.r_[q, 0])
    X = np.stack([a.flatten() for a in np.meshgrid(t, t, t)])
    # near zero append limiting homogeneous ratios, and halo
    Y = X / np.maximum(abs(X).max(axis=0), 0.0001)
    X = np.column_stack([X, Y * 1e-4, Y * 0.16, Y * 0.43])
    return X[
        :,
        (np.sum(abs(X), axis=0) > 0)
        & (np.min(X, axis=0) >= -m)
        & (np.max(X, axis=0) <= M),
    ]


def monoms(deg, prop=0):
    return [
        (i, k - i)
        for k in range(4, deg + 1)
        for i in range(1 if prop else 0, k if prop else k + 1)
    ]


def control(d, m, M, N=6, n=12, der=1, guard=0.001, mode=0, grid=None, extra=0):
    # homogeneous controls of degree >=4
    if grid is None:
        grid = triples(None, m, M, n)
    u, x, y = grid
    du = -d * u - feedback(d, x)
    dx = -d * x - feedback(d, y)
    fs = monoms(N, 1)
    ws = monoms(N, 0)
    p = feedback(d, x) if mode else x
    q = feedback(d, y) if mode else y
    r = feedback(d, u) if mode else u
    dp = dx * (1 - D(d, x)) if mode else dx
    # L*g^2*du^2 <= D(u) + dF +W(u,x)-W(x,y)
    cols = [u**k for k in range(4, N + 1)]
    cols += [i * u ** (i - 1) * du * p**j + j * u**i * p ** (j - 1) * dp for i, j in fs]
    cols += [u**i * p**j - x**i * q**j for i, j in ws]
    norm = u**4 + x**4 + y**4
    mat = -np.stack(cols, axis=1)
    mat = np.column_stack([0 * u, D(d, u) ** 2 * du**2, 0 * u, 0 * u, 0 * u, mat])
    return mat / norm[:, None], np.zeros(len(u)) - guard, fs, ws


def pairs(d, m, M, N=6, n=31):
    t = np.linspace(-m, M, 2 * n + 1)
    grid = np.r_[-m * np.linspace(0, 1, n + 1), M * np.linspace(0, 1, n + 1)]
    u, v = np.meshgrid(grid, grid)
    u = u.flatten()
    v = v.flatten()
    a = np.linspace(0, min(m, M), n + 1)
    u = np.r_[u, a]
    v = np.r_[v, -a]
    for j in np.linspace(-2, 3, 16):
        y = -a + j * a * a
        u = np.r_[u, a[y >= -m]]
        v = np.r_[v, y[y >= -m]]
    ok = u * u + v * v > 0
    u, v = u[ok], v[ok]
    r = res(d, u)
    s = res(d, v)
    t = u**4 + v**4
    mat = np.stack(
        [r * r + s * s, 0 * u, (r - s) ** 2, -((u + v) ** 2), (u + v) * (r + s)]
        + [u**k + v**k for k in range(4, N + 1)],
        axis=1,
    )
    return mat / t[:, None], (u * r + v * s) / t


def freq(d, w, h):
    q = sqrt(1 - d * d)
    P = acos(-d) / q
    A = pi / q - P
    k = 1 / (P + d)
    B = 1 + (d + 1j * w) * np.exp(1j * w * h)
    b = B.real
    m = abs(B) ** 2
    t = (A + h) * w
    a = 2 * np.cos(t / 2) ** 2
    e = 2 - a
    rhs = b - k * w * B.imag
    mat = np.stack([m, m * w * w, e * m, -a, a * b], axis=1)
    return -mat / m[:, None], -rhs / m


def make_prob(d, m, M, N=7, n=14, guard=0.00024, mg=0.0016, mode=0, reg=0.0004, pc=45):
    f, b = frequencies(d, Hmin=0, tight=False)
    pts = triples(None, m, M, n)
    gen = np.random.default_rng(854)
    pp = gen.uniform(-m, M, size=(3, 8000))
    for j in range(3):
        pp[j, 1000 * j : 1000 * j + 500] = -m
        pp[j, 1000 * j + 500 : 1000 * j + 1000] = M
    pp[:, 5000:6000] *= 1e-4
    pp[:, 6000:] *= 0.42
    grid = np.column_stack([pts, pp])
    E, g, fs, ws = control(d, m, M, N, n, der=1, guard=guard, mode=mode, grid=grid)
    B, h = pairs(d, m, M, N, pc)
    L = E.shape[1]

    def pad(f):
        return np.pad(f, ((0, 0), (0, L - f.shape[1])))

    t = np.vstack([pad(-f[:, :5] / f[:, 0, None]), E, pad(B)])
    u = np.r_[-b / f[:, 0] - mg, g, h]
    gamma = np.r_[0.9 * np.ones(len(b)), 0.21 * np.ones(len(g)), np.ones(len(h))]
    t = np.column_stack([t, gamma])
    bounds = (
        [(-5, 5), (0.13, 3), (0.05, 6), (0.01, 3), (-4, 4)]
        + [(-2, 2)] * (L - 5)
        + [(-1, 0.02)]
    )
    c = [0] * L + [-1]
    tmp = -np.eye(L - 5)
    rr = np.hstack([np.zeros((L - 5, 5)), tmp, np.zeros((L - 5, 1))])
    t = np.vstack(
        [
            np.pad(t, ((0, 0), (0, len(tmp)))),
            np.hstack([rr, tmp]),
            np.hstack([-rr, tmp]),
        ]
    )
    u = np.r_[u, np.zeros(2 * len(tmp))]
    bounds += [(0, None)] * len(tmp)
    c += [reg] * len(tmp)
    idx = np.arange(len(t))[::150]
    idx = np.unique(np.r_[idx, np.arange(len(t) - 2 * (L - 5), len(t))])
    sub, q = t[idx], u[idx]
    for it in range(220):
        a = linprog(
            c,
            A_ub=sub,
            b_ub=q,
            bounds=bounds,
            method="highs",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )
        if not a.success:
            raise ArithmeticError(a.message)
        err = t @ a.x - u
        if np.max(err) > 3e-7:
            jj = np.argpartition(err, -70)[-70:]
            jj = jj[err[jj] > 1e-7]
            if it % 6 == 5:
                keep = a.ineqlin.residual < 1e-5
                sub, q = sub[keep], q[keep]
            sub = np.vstack([sub, t[jj]])
            q = np.r_[q, u[jj]]
            continue
        # Optimize the frequency value more closely, expand triple data if needed
        x = a.x[: L + 1]
        score = x[-1]
        scale = 1e-5 if score < 0.004 else 2e-5
        P = acos(-d) / sqrt(1 - d * d)
        w, hh = np.meshgrid(
            np.linspace(0, 3.8, 301), P * (1 - np.linspace(0, 1, 117) ** 1.4)
        )
        nz = (abs(w - sqrt(1 - d * d)) + abs(hh - P)) > 1.0e-7
        w, hh = w[nz], hh[nz]
        f1, b1 = freq(d, w, hh)
        e = f1 @ x[:5] - b1 + mg + 0.9 * score
        if e.max() > scale:
            i = e.argmax()

            def fun(p):
                z, c0 = freq(d, np.array(p[:1]), np.array(p[1:]))
                return float((c0 - z @ x[:5])[0])

            opt = minimize(
                fun,
                [w[i], hh[i]],
                method="Nelder-Mead",
                bounds=[(0, 4), (0, P)],
                options={"xatol": 1.0e-11, "fatol": 1.0e-10},
            )
            f1, b1 = freq(d, opt.x[:1], opt.x[1:])
            f1 = np.pad(f1, ((0, 0), (0, t.shape[1] - 5)))
            f1[:, L] = 0.9
            sub = np.vstack([sub, f1])
            q = np.r_[q, b1 - mg]
            continue
        # Sector coefficient rounding will be checked later.
        return score, x[:-1], it
    raise ArithmeticError("too many passes")


def radius(d):
    return cap(d, n=90, N=2048)[:2]


def job(arg):
    j, width, N, mesh, margin, extra = arg
    d = j / 1000
    a, b = radius(max(0, d - width / 1000))
    c, e = radius(min(0.7, d + width / 1000))
    m = ceil((max(a, c) + margin) * 1000) / 1000
    M = ceil((max(b, e) + 1.8 * margin) * 1000) / 1000
    score, x, it = make_prob(d, m, M, N=N, n=mesh, reg=0.00022, **extra)
    xs = np.rint(x * 10**10).astype(np.int64)
    return j, m, M, score, xs, it


def tabulate(grid, name, N=7, mesh=15, margin=0.01, workers=3, **extra):
    tasks = []
    for i, j in enumerate(grid):
        wid = max(j - grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)] - j)
        tasks.append((j, wid, N, mesh, margin, extra))
    with Pool(workers) as pool, open(name, "w") as fout:
        for j, m, M, b, x, it in pool.imap(job, tasks):
            print(j, round(m * 1000), round(M * 1000), *x, file=fout, flush=True)
            print(
                "%03d %.3f %.3f %.6f " % (j, m, M, b),
                np.round(x[:5] / 1e10, 5),
                it,
                flush=True,
            )


if __name__ == "__main__":
    # Untrimmed grid. The last retained row is j=600.
    tabulate(list(range(0, 701, 20)), "base.tab", N=7, mesh=18, margin=0.013)
    rows = Path("base.tab").read_text().splitlines()[:31]
    assert len(rows) == 31
    Path("table.txt").write_text("\n".join(rows) + "\n")
    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "run.py"
    )
    module = ast.parse(path.read_text())
    lits = [
        node.value.value
        for node in module.body
        if isinstance(node, ast.Assign)
        and isinstance(node.targets[0], ast.Name)
        and node.targets[0].id == "ROWS"
    ]
    assert len(lits) == 1
    gold = [line.split() for line in lits[0].splitlines() if line.strip()]
    diff = [j for j, (a, b) in enumerate(zip(gold, rows)) if a != b.split()]
    assert len(gold) == 31 and not diff, ("Different rows", diff)
    print("All 31 rounded rows match the proof table exactly.")
```

## `nicholson/search/dual.py`

```python
from search import *


def dual(r, R, s, S, l, h, sign, N=16, J=4, mode=0, P=6):
    low, high, err, L = setup(r, R, s, S, l, h, sign, N, J)
    n = N * J
    if np.any(high < low - 1e-10):
        return 10, np.zeros(n)
    K = n + N + 1
    if mode == 0:
        pairs = [((r + R) / 2, S)]
    if mode == 1:
        pairs = [((r + R) / 2, S), ((r + R) / 2, s)]
    if mode == 2:
        pairs = [(p, t) for p in (r, R) for t in (s, S)]
    if mode == 3:
        pairs = [(R, s), (r, S)]
    blocks = []
    nr = len(pairs)
    for idx, (p, t) in enumerate(pairs):
        # each z-variable contributes (w_{i-1}-w_i)z_i - sp/2N(w_{i-1}+w_i)z_i
        # and -(w_{i-1-N}+w_{i-N})t/2N G(z_i)
        a = p * t / (2 * N)
        b = t / (2 * N)
        A = sparse.diags([-1 - a, 1 - a], [0, -1], shape=(K, n), format="csr")
        B = sparse.diags([-b, -b], [-N, -N - 1], shape=(K, n), format="csr")
        I = sparse.diags([-1], [n + idx * K], shape=(K, n + nr * K + 1), format="csr")
        I = I[:, n:]
        for j, z in enumerate(np.linspace(low, high, P)):
            for aa in [l, h] if j == 0 or j + 1 == P else [l]:
                blocks.append(
                    sparse.hstack(
                        [A.multiply(z[:, None]) + B.multiply(G(aa, p, z)[:, None]), I]
                    )
                )
        m = np.zeros(n + nr * K + 1)
        m[n + idx * K : n + (idx + 1) * K] = 1
        m[-1] = -1
        blocks.append(sparse.csr_matrix(m[None, :]))
    M = sparse.vstack(blocks, format="csc")
    obj = np.zeros(n + nr * K + 1)
    obj[-1] = 1
    res = linprog(
        obj,
        A_ub=M,
        b_ub=np.zeros(M.shape[0]),
        bounds=[(-1.0, 1.0)] * n + [(None, None)] * (nr * K + 1),
        method="highs",
        options={"threads": 1},
    )
    if res.status != 0:
        return -99, None
    w = res.x[:n]
    bnd = check(w, low, high, r, R, s, S, l, h, sign, N, J, err, L)
    return -bnd, w


if __name__ == "__main__":
    for r in [0, 0.08, 0.15, 0.22, 0.30]:
        for a in [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]:
            delta = 0.02
            h = a + 0.05
            v = [
                dual(
                    r,
                    r + delta,
                    r + 1.50,
                    r + 1.54 + delta,
                    a,
                    h,
                    sgn,
                    N=16,
                    J=5,
                    mode=2,
                )[0]
                for sgn in (1, -1)
            ]
            print(r, a, np.round(v, 5), flush=True)
```

## `nicholson/search/extend.py`

```python
from dual import *
from model import f
import sys
import os
from multiprocessing import Pool


def params(j):
    r = j / 100
    R = (j + 1) / 100
    return r, R, f(r) - 0.004, f(R) + 0.014 + 0.04 * r


def trial(args):
    j, sgn = args
    r, R, s, S = params(j)
    N = 16
    J = 4
    rows = []
    scale = 100000

    def test(left, right):
        l = left / 10000
        h = right / 10000
        orig, w = dual(r, R, s, S, l, h, sgn, N=N, J=J, mode=2, P=9)
        if w is None or sum(abs(w)) == 0:
            return -1, None
        wi = np.rint(w * scale).astype(int)
        lo, hi, err, L = setup(r, R, s, S, l, h, sgn, N, J)
        m = -check(wi / scale, lo, hi, r, R, s, S, l, h, sgn, N, J, err, L)
        return m, wi

    def record(left, right):
        m, wi = test(left, right)
        if m < 0.00075:
            if right - left <= 25:
                raise ArithmeticError((j, sgn, left, right, m))
            mid = (left + right) // 2
            record(left, mid)
            record(mid, right)
            return
        rows.append((j, sgn, left, right, m, wi))

    scale0 = 750 if sgn > 0 else 1000
    for left in range(0, 6000, scale0):
        record(left, min(6000, left + scale0))
    with open("proof/p%02d_%d" % (j, sgn), "w") as stream:
        for j, sgn, left, right, m, wi in rows:
            w = wi.tolist()
            while w and w[-1] == 0:
                w.pop()
            print(j, sgn, left, right, *w, file=stream)
    return j, sgn, len(rows), min(q[4] for q in rows)


if __name__ == "__main__":
    os.makedirs("proof", exist_ok=True)
    jobs = [(j, sgn) for j in range(32, 50) for sgn in (1, -1)]
    with Pool(3) as pool:
        for row in pool.imap_unordered(trial, jobs):
            print(*row, flush=True)
```

## `nicholson/search/extend0.py`

```python
from dual import *
from model import f
import sys
import os
from multiprocessing import Pool


def params(j):
    r = j / 100
    R = (j + 1) / 100
    return r, R, f(r) - 0.004, f(R) + 0.014 + 0.04 * r


def trial(args):
    j, sgn = args
    r, R, s, S = params(j)
    N = 16
    J = 4
    rows = []
    scale = 100000

    def test(left, right):
        l = left / 10000
        h = right / 10000
        orig, w = dual(r, R, s, S, l, h, sgn, N=N, J=J, mode=2, P=9)
        if w is None or sum(abs(w)) == 0:
            return -1, None
        wi = np.rint(w * scale).astype(int)
        lo, hi, err, L = setup(r, R, s, S, l, h, sgn, N, J)
        m = -check(wi / scale, lo, hi, r, R, s, S, l, h, sgn, N, J, err, L)
        return m, wi

    def record(left, right):
        m, wi = test(left, right)
        if m < 0.00075:
            if right - left <= 25:
                raise ArithmeticError((j, sgn, left, right, m))
            mid = (left + right) // 2
            record(left, mid)
            record(mid, right)
            return
        rows.append((j, sgn, left, right, m, wi))

    scale0 = 300
    for left in range(0, 6000, scale0):
        record(left, min(6000, left + scale0))
    with open("proof/p%02d_%d" % (j, sgn), "w") as stream:
        for j, sgn, left, right, m, wi in rows:
            w = wi.tolist()
            while w and w[-1] == 0:
                w.pop()
            print(j, sgn, left, right, *w, file=stream)
    return j, sgn, len(rows), min(q[4] for q in rows)


if __name__ == "__main__":
    os.makedirs("proof", exist_ok=True)
    jobs = [(j, sgn) for j in range(0, 2) for sgn in (1, -1)]
    with Pool(3) as pool:
        for row in pool.imap_unordered(trial, jobs):
            print(*row, flush=True)
```

## `nicholson/search/mine.py`

```python
from dual import *
from model import f
import sys
import os
from multiprocessing import Pool


def params(j):
    r = j / 100
    R = (j + 1) / 100
    return r, R, f(r) - 0.004, f(R) + 0.014 + 0.04 * r


def trial(args):
    j, sgn = args
    r, R, s, S = params(j)
    N = 16
    J = 4
    rows = []
    scale = 100000

    def test(left, right):
        l = left / 10000
        h = right / 10000
        orig, w = dual(r, R, s, S, l, h, sgn, N=N, J=J, mode=2, P=9)
        if w is None or sum(abs(w)) == 0:
            return -1, None
        wi = np.rint(w * scale).astype(int)
        lo, hi, err, L = setup(r, R, s, S, l, h, sgn, N, J)
        m = -check(wi / scale, lo, hi, r, R, s, S, l, h, sgn, N, J, err, L)
        return m, wi

    def record(left, right):
        m, wi = test(left, right)
        if m < 0.00075:
            if right - left <= 25:
                raise ArithmeticError((j, sgn, left, right, m))
            mid = (left + right) // 2
            record(left, mid)
            record(mid, right)
            return
        rows.append((j, sgn, left, right, m, wi))

    scale0 = (
        (300 if j < 9 else 400 if j < 23 else 500)
        if sgn > 0
        else (300 if j < 8 else 400 if j < 13 else 500 if j < 20 else 600)
    )
    for left in range(0, 6000, scale0):
        record(left, min(6000, left + scale0))
    with open("proof/p%02d_%d" % (j, sgn), "w") as stream:
        for j, sgn, left, right, m, wi in rows:
            w = wi.tolist()
            while w and w[-1] == 0:
                w.pop()
            print(j, sgn, left, right, *w, file=stream)
    return j, sgn, len(rows), min(q[4] for q in rows)


if __name__ == "__main__":
    os.makedirs("proof", exist_ok=True)
    jobs = [(j, sgn) for j in range(2, 32) for sgn in (1, -1)]
    with Pool(3) as pool:
        for row in pool.imap_unordered(trial, jobs):
            print(*row, flush=True)
```

## `nicholson/search/model.py`

```python
from math import *
import numpy as np


def f(r):
    return 1.5 + 0.8 * r + 0.4 * r * r


def H(r, z, sign):
    q = sign * z
    return sign * ((1 + r) * np.expm1(q) - r * q * np.exp(q))


def contract(r, R, S, n=128, N=256):
    v = -expm1(-S * r) / r if r else S
    theta = exp(-S * R)
    assert 1 - v * R > 0
    m = v * (1 + R)
    assert m < 1 / R
    M = v * H(r, m, 1)

    def update(d, D, sign):
        l = 0
        p = D
        low = r if sign < 0 else R
        high = R if sign < 0 else r

        def g(z):
            return H(high, z, sign)

        for _ in range(25):
            x = (l + p) / 2
            if H(low, x, sign) > R * d:
                p = x
            else:
                l = x
        b = g(D)
        cut = min(v, (D - p) / (b + D * R))
        x = np.linspace(0, cut, N + 1)[1:]
        I = (v - cut) * b + cut * np.mean(g(np.minimum(D, (p + b * x) / (1 - R * x))))
        l = 0
        z = p
        for _ in range(25):
            a = (l + z) / 2
            if g(a) >= r * (I - theta * a):
                z = a
            else:
                l = a
        return min(d, I - theta * l)

    for i in range(n):
        m = update(m, M, -1)
        M = update(M, m, 1)
    return m, M


if __name__ == "__main__":
    for r in [0.02, 0.04, 0.06, 0.09, 0.13, 0.15, 0.18, 0.2, 0.24, 0.28, 0.3, 0.31]:
        for w in [0.01, 0.0025]:
            R = r + w
            S = f(R) + 0.018
            m, M = contract(r, R, S, 80, 128)
            print(r, w, round(S, 5), round(m, 5), round(M, 5))
```

## `nicholson/search/search.py`

```python
import numpy as np
from math import *
from scipy.optimize import linprog
from scipy import sparse
import time, functools


# G is convex on these normalized bands.
def G(a, r, x):
    if not a:
        return x
    u = a * x
    return ((1 + r) * np.expm1(u) - r * u * np.exp(u)) / a


def Gp(a, r, x):
    return (1 - r * a * x) * np.exp(a * x)


def b(a, r):
    return 1 + (2 / 3 * (1 - r)) * a + 0.22 * a * a


def setup(r, R, s, S, l, h, sign, N=16, J=4):
    H = b(h, r)
    L = b(l, R)
    U = S * (R + G(h, r, 1))
    D = S * (R * H - G(l, R, -H))
    e = exp(h)
    A1 = max(U, D)
    A2 = S * (R + e) * A1
    A3 = S * ((R + e) * A2 + h * e * A1 * A1)
    n = J * N
    x = np.arange(n + N + 1) / N
    t = x - 1
    if sign > 0:
        lower = 0.0
        upper = 1.0
        for i in range(32):
            mid = (lower + upper) / 2
            if -G(h, r, -mid) >= R:
                upper = mid
            else:
                lower = mid
        assert -G(h, r, -upper) >= R
        lo1, hi1 = -upper, -r
        lo0, hi0 = 1.0, 1.0
    else:
        lo1, hi1 = r * L / max(1, Gp(h, r, R * H)), R * H
        lo0, hi0 = -H, -L
    low = np.maximum(
        -H,
        np.maximum(
            lo1 + np.minimum(-D * t, U * t), lo0 - np.minimum(D * x, A2 * x * x / 2)
        ),
    )
    high = np.minimum(
        1,
        np.minimum(
            hi1 + np.maximum(U * t, -D * t), hi0 + np.minimum(U * x, A2 * x * x / 2)
        ),
    )
    return low, high, A3 / (12 * N**3), L


def solve(r, R, s, S, l, h, sign, N=16, J=4, mode=0):
    low, high, err, L = setup(r, R, s, S, l, h, sign, N, J)
    n = N * J
    if np.any(high < low - 1e-10):
        return 10, np.zeros(n)
    # Variables z_0 to z_{n+N}, v_0 to v_n. v_j = G(z_{j+N}).
    t = (s + S) / 2
    d = (r + R) / 2
    p = n + N + 1
    v = low[N:]
    u = high[N:]
    # Center coefficients and full amplitude range
    l0, h0 = l, h
    if mode:
        l0 = h0 = (l + h) / 2
    diff = np.maximum(1e-10, u - v)
    slope = (G(h0, d, u) - G(h0, d, v)) / diff
    intercept = G(h0, d, v) - slope * v
    inst = t * d / (2 * N)
    lag = t / (2 * N)
    mats = [
        sparse.diags(
            [(-1 - inst) * np.ones(n), (1 - inst) * np.ones(n)], [0, 1], shape=(n, p)
        ),
        sparse.diags([-lag * np.ones(n), -lag * np.ones(n)], [0, 1], shape=(n, n + 1)),
    ]
    eq = sparse.hstack(mats)
    blocks = []
    bs = []

    def line(m, b, a):
        blocks.append(
            sparse.hstack(
                (sparse.csr_matrix((n + 1, N)), sparse.diags(-m), sparse.eye(n + 1) * a)
            )
        )
        bs.append(b)

    line(slope, intercept, 1)
    for z in np.linspace(v, u, 7):
        sl = Gp(l0, d, z)
        line(-sl, z * sl - G(l0, d, z), -1)
    lower, upper = low.copy(), high.copy()
    if sign > 0:
        lower[0] = -1
        upper[0] = 1.05
    else:
        lower[0] = -max(-lower[0], L + 0.05)
        upper[0] = 1.0
    obj = np.zeros(p + n + 1)
    obj[0] = -sign
    res = linprog(
        obj,
        A_ub=sparse.vstack(blocks),
        b_ub=np.hstack(bs),
        A_eq=eq,
        b_eq=np.zeros(n),
        bounds=list(zip(lower, upper)) + [(None, None)] * (n + 1),
        method="highs",
        options={"threads": 1},
    )
    if res.status != 0:
        return -99, None
    w = res.eqlin.marginals
    # c - w A, c=-sign, thus sign + w A.
    bnd = check(w, low, high, r, R, s, S, l, h, sign, N, J, err, L)
    return -bnd, w


def check(w, lo, hi, r, R, s, S, l, h, sign, N, J, err, L):
    n = len(w)
    mx = -1e9
    for p in (r, R):
        for t in (s, S):
            c = np.zeros(n + N + 1)
            g = np.zeros(n + N + 1)
            w0 = w * t / (2 * N)
            c[:n] += -w - w0 * p
            c[1 : n + 1] += w - w0 * p
            g[N:-1] -= w0
            g[N + 1 :] -= w0
            # Direct calculation including the constraint on z0.
            z = np.linspace(lo, hi, 33)
            f = c * z + g * np.where(g >= 0, G(h, p, z), G(l, p, z))
            B = np.max(f, axis=0) + np.maximum(-g, 0) * h * exp(h) * (hi - lo) ** 2 / (
                32 * 32 * 8
            )
            mx = max(mx, np.sum(B) + np.sum(abs(w)) * err)
    return mx


if __name__ == "__main__":
    for r in [0, 0.02, 0.08, 0.15, 0.22, 0.30]:
        for a in [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]:
            delta = 0.02
            h = a + 0.05
            v = [
                solve(r, r + delta, r + 1.50, r + 1.54 + delta, a, h, sgn, N=20, J=5)[0]
                for sgn in (1, -1)
            ]
            print(r, a, np.round(v, 5), flush=True)
```
