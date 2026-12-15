# Global stability of the endemic SAIRS equilibrium

**A Lean proof proposed for independent review, 15 December 2026.** This note accompanies desk candidate **#10332** on the [biology problem page](https://lefttosolve.com/biology/p/sairs-global-stability-conjecture). A local check has accepted the [proposed statement](https://github.com/0thomas/left-to-solve-biology/blob/5699695aa316ad98d177f0def69e4b07cf7e3a9f/Statements/sairs-global-stability-conjecture.lean) and the [formal proof](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean). The proof checks with the three permitted axioms. The statement still needs review against the original paper. See [the reproduction section](#reproduction) for the commits, checks and a second Lean statement with only the initial point assumed interior.

The proof builds on [CaseyRDolan’s proposed analytical argument in PR 769](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/769), including its use of a variable logarithmic scale. The present argument handles transmission and turnover endpoints, proves persistence directly and replaces the final polynomial subdivision with a quadratic bound. A separate [three-box contribution](https://github.com/0thomas/left-to-solve-biology/tree/692a199fc1d290405322a60e0f7bf707fa81a9b7/evidence/sairs-global-stability-conjecture/0thomas-1) is unnecessary for the general proof.

When the reproduction number exceeds one, every solution starting with all four population fractions positive tends to the same endemic equilibrium, provided such an interior state exists. The equilibrium is also Lyapunov stable. The result requires no comparison between the transmission rate $\beta_A$ and the recovery rate $\delta_I$.

### The model

For constant nonnegative rates, let $\lambda=\beta_A A+\beta_I I$. The four components are susceptible, asymptomatically infected, symptomatically infected and recovered or vaccinated. In *Global stability of SAIRS epidemic models*, [Ottaviano, Sensi and Sottile (2022)](https://arxiv.org/abs/2109.05122) give the system

```math
\begin{aligned}
 S' &= \mu-\lambda S-(\mu+\nu)S+\gamma R, &
 A' &= \lambda S-(\alpha+\delta_A+\mu)A,\\
 I' &= \alpha A-(\delta_I+\mu)I, &
 R' &= \delta_A A+\delta_I I+\nu S-(\gamma+\mu)R .
\end{aligned}
```

The domain is the relative interior $\Omega=\{(S,A,I,R)>0\mid S+A+I+R=1\}$. This is precisely the interior in the three independent coordinates after eliminating $R$. Write

```math
 a=\alpha+\delta_A+\mu,\quad b=\delta_I+\mu,\quad m=\mu+\nu+\gamma,\quad
 R_0=\left(\beta_A+\frac{\alpha\beta_I}{b}\right)\frac{\gamma+\mu}{am}.
```

### Theorem

Assume $a,b,m>0$ so that the threshold is defined, and suppose $R_0>1$. An equilibrium in $\Omega$ exists exactly when

```math
 \alpha>0 \qquad\text{and}\qquad \delta_A+\delta_I+\nu>0. \tag{1}
```

Under (1), every initial point in $\Omega$ gives a unique forward solution, which stays in $\Omega$ for all $t\ge0$. There is exactly one equilibrium $e$ in $\Omega$. Every such solution converges to $e$. For each $\varepsilon>0$ there is a $\delta>0$ such that $\|y(0)-e\|_\infty<\delta$ implies $\|y(t)-e\|_\infty<\varepsilon$ for all $t\ge0$.

### Why the qualifications matter

The threshold implies $\gamma+\mu>0$ and $\beta_A+\beta_I>0$. At an interior equilibrium, $\alpha A=bI$ forces $\alpha>0$, and the $R$ equation forces positive inflow. These facts explain every strict rate assumption in the Lean statement. In particular all strictly positive rates are covered. On the excluded face $A=I=0$ the two infected fractions stay zero.

## 1. The normalized system

### Existence for all forward times

Clip each input coordinate of the vector field to $[0,1]$. The clipped field is bounded and globally Lipschitz because the polynomial field is continuously differentiable on the cube. Picard–Lindelöf gives solutions on arbitrary finite intervals and uniqueness makes them agree. If any component is nonpositive its clipped derivative is nonnegative, so the solution stays nonnegative. The sum $N$ of the four fractions satisfies $N'=\mu(1-\widehat N)$ where $\widehat N$ is the sum after clipping. When $N\le1$ it equals $\widehat N$, and when $N\ge1$ we have $\widehat N\ge1$. Thus $N(0)=1$ implies $N=1$.

Clipping is now inactive. Each component $u$ satisfies $u'\ge -c_u u$ for a constant $c_u$, which preserves strict positivity. Uniqueness also holds among unrestricted solutions of the original field. On any finite time interval, their images lie in a common compact ball on which the field is Lipschitz.

### Equilibrium and coordinates

Use the following constants throughout the proof.

```math
\begin{gathered}
 g=\gamma,\quad k=b+\alpha,\quad P=b\beta_A+\alpha\beta_I,\quad
 S_0=(\mu+g)/m,\quad L=P S_0-ab,\\
 D=ab+gk,\quad C=a+b+g,\quad K=mL/D,\quad
 \rho=\beta_A/P,\quad \sigma=ab\rho,\quad \ell=a+b-\sigma,\\
 M=\max(a,b),\qquad n=\min(a,b),\qquad J=g(1-k\rho).
\end{gathered}
```

Since $R_0=P S_0/(ab)>1$, both $L$ and $K$ are positive. We have $0\le g\le m$, $b<k\le a+b$, $0\le b\rho\le1$ and $\ell\ge b$. Solving the equilibrium equations gives

```math
 S_{*}=\frac{ab}{P},\qquad A_{*}=\frac{bK}{P},\qquad I_{*}=\frac{\alpha K}{P},\qquad
 R_{*}=\frac{\delta_A A_{*}+\delta_I I_{*}+\nu S_{*}}{\gamma+\mu}.
```

All four entries are positive and sum to one by substitution. The new variables and the functions used below are

```math
\begin{gathered}
 X=P S-ab,\qquad r=\frac{I'}I=\frac{\alpha A}I-b,\qquad Z=I/I_{*},\\
 H=1+\rho r,\qquad T=\frac{r(r+\ell)}{H},\qquad Q=D+\frac{Jr}{H}.
\end{gathered}
```

They are well defined since $r>-b$ and $H>0$. The inverse is $S=(X+ab)/P$, $A=(r+b)ZK/P$, $I=\alpha ZK/P$, $R=1-S-A-I$. Direct differentiation gives

```math
 \begin{aligned}
 X'&=m(L-X)-KZH(X+Q),\\
 r'&=H(X-T)=(X+ab)H-(r+a)(r+b),\qquad Z'=rZ .
 \end{aligned}\tag{2}
```

In particular $HQ=D+(\sigma+g)r$ and $Q=ab+g(k+r)/H\ge ab$. Set $v=rZ$, $z=Z-1$, $\mathcal{F}=ZH=Z+\rho v$ and $W=Z(r+\ell)$. Two identities will cancel the incidence terms in the Lyapunov derivatives.

```math
 v'=\mathcal{F} X-\ell v,\qquad W'=\mathcal{F} X. \tag{3}
```

### Case convention

Take $h=1/\rho$ when $\rho>0$. When $\beta_A=0$ take any $h>a+b$ to select a case, while keeping $\rho=0$ in (2). Always $h\ge b$ and $0\le \rho\le 1/h$. All uses of $\rho=1/h$ below occur with $\rho>0$.

## 2. Keeping trajectories away from the boundary

We show that every trajectory eventually lies in a compact subset of

```math
 \mathcal U=\{X>-ab,\ r>-n,\ Z>0\},\qquad\text{with}\quad T(r)\le L .
```

An eventual lower bound may depend on the initial point. A scalar inequality $u'\ge c-du$ with $c,d>0$ provides such a positive bound.

### A positive lower bound for $S$

Set $U=S+R$, $V=U+I/2$, $\beta=\beta_A+\beta_I$, and $c=\min(\alpha/2,b)$. Since $U'=(\delta_A+\mu)A+bI-\lambda S$ and $\lambda\le\beta$, we have

```math
 V'\ge c-(c+\beta)V,\quad U'\ge 2bV-(2b+\beta)U,\quad
 S'\ge(\mu+g)U-(m+\beta)S.
```

Use the three comparisons in order. This also covers $\mu=0$. Now $X+ab$ has a positive lower bound, and $X,Z$ are bounded above by the simplex constraints.

### The transmission endpoint and the growth ratio

For $b\rho<1$ we have $H\ge1-b\rho$. If $b\rho=1$, then $\ell=b$ and $W=bZH$. With $c_0=Kg(k-b)/b$, equations (2)–(3) give

```math
 \frac{\,\mathrm{d}}{\,\mathrm{d} t}\left(\log W+\frac{X-c_0Z}{mb}\right)
 =\frac{mL-W[K(X/b+a+g)+c_0]}{mb}.
```

This is nonnegative whenever $W$ is small enough. The correction to $\log W$ is bounded, so the expression cannot decrease below a fixed level. Thus $W$, hence $H=W/(bZ)$, has a positive lower bound.

In (2), $(X+ab)H$ is now bounded below by a positive constant. On $-b<r\le -n$ the product $(r+a)(r+b)$ is nonpositive and stays small just above $-n$. Hence $r'$ is bounded below by a positive constant up to $-n+\varepsilon$ for some $\varepsilon>0$. For large $r$ the negative quadratic dominates. This confines $X,r$ to a compact rectangle in $X>-ab,\ r>-n$.

### A lower bound for the infected fraction

On the rectangle choose $0<c_1\le H/(r+\ell)\le c_2$. For sufficiently small $W$, (2) gives $X'\ge m(L/2-X)$. Take $d=2c_2/(Lc_1)$ and set

```math
 \Psi=\log W-\frac{c_2}{md}e^{-dX},\qquad
 \Psi'\ge\frac{H}{r+\ell}X+c_2e^{-dX}(L/2-X)\ge0
```

whenever $W$ is that small. For $X\le0$ use $c_2e^{-dX}\ge c_2$. Both terms are nonnegative on $[0,L/2]$. For $X>L/2$, $e^{dX}\ge dX\ge c_2/c_1$. As before the bounded correction gives a lower bound for $W$ and then for $Z$.

Finally (2) forces $X\le L-\varepsilon$ eventually for some $\varepsilon>0$. While $T\ge L$ we have $r>0$ and $T'=(2r+\ell-\rho T)(X-T)\le-b\varepsilon$ since $2r+\ell-\rho T=r+(r+\ell)/H\ge b$ by $\ell\ge b$ and $b\rho\le1$. This proves the asserted confinement.

### What remains to prove

For each set of parameters, we construct one continuous function $V$ on $\mathcal U$ that is positive except at $(0,0,1)$, where it vanishes. We check that its derivative along (2) is continuous and nonpositive when $T\le L$, with equality forcing $r=0$. Section 7 shows why these conditions imply both claims about stability.

## 3. Two quadratic constructions

Use $\mathcal{E}(y)=y-1-\log y$ for $y>0$. This function is nonnegative, vanishing only at $y=1$. The first two cases use the linear identity $(X/K+v)'=-mX/K-Cv-Dz$, obtained by adding (2) and (3).

### Case 1. The range $h\le M$

Here $\rho=1/h$ and $\ell\ge h$ since $b\le h\le M$ and $(h-a)(h-b)\le0$. Start with

```math
 V_0=\frac{h^2}K\left[\mathcal{E}(\mathcal{F})+\left(\frac{\ell}h-1\right)\mathcal{E}(Z)\right],
 \qquad
 V_0'=\frac XK(v+hz)-\frac{(\ell-h)v^2}{KZ\mathcal{F}}.
```

Put $c=C-m$, $d_1=D-mc$, $F_0=X/K+v+cz$, $U=m+h$ and $\omega=mh$.
Then $F_0'=-mF_0-d_1 z$. Moreover $B_1=CU-D-\omega>0$, because

```math
 B_1=(m-g)(a+b-h)+g(a+b-k)+gm+h(a+b)-ab
```

and the last difference is at least $b^2$.

When $d_1\ne0$, set $s=-F_0/d_1$, $y=z-ms$ and $p=v-my$. Then $s'=y$, $y'=p$,
$-X/K=p+Cy+Ds$ and $v+hz=p+Uy+\omega s$. Add the quadratic

```math
 V=V_0+\tfrac12\left[(C+U)y^2+2(D+\omega)ys+(C\omega+UD)s^2\right].
```

Its matrix has determinant $C^2\omega+U^2D+(D+\omega)B_1>0$. Multiplying the two expressions for $-X/K$ and $v+hz$ gives

```math
 -V'\ge p^2+B_1 y^2+D\omega s^2.
```

When $d_1=0$, $c=D/m>0$. Instead put $P_2=U^2/(mhc)+1/(h+c)$ and take

```math
 V=V_0+\tfrac12[(h+c)z^2-2zF_0+P_2F_0^2],\quad
 -V'\ge v^2+hc z^2-UzF_0+mP_2 F_0^2 .
```

Both quadratics are positive definite by their determinants. In either construction $V=0$ forces $z=F_0=0$ and $\mathcal{F}=1$, hence $r=X=0$. Zero dissipation forces $v=0$.

### Case 2. The range $h>M$ and $D\le mC$

Set $\Lambda=K\mathcal{F}$, $B_2=m^2+mC-D\ge m^2$ and $Y_2=-X/K-v-Dz/m$. Since $Y_2'=-mY_2-d_1v/m$, differentiation gives

```math
\begin{aligned}
 V&=\frac{v^2}{2\Lambda}+\frac{D}{2m}z^2+\frac{m}{2B_2}Y_2^2,\\
 -V'&=\left(1-\frac{m^2}{B_2}\right)v^2+\frac{m^2}{B_2}(Y_2+v)^2
    +\left(\ell+\frac{\Lambda'}{2\Lambda}\right)\frac{v^2}{\Lambda}.
\end{aligned}
```

Indeed $\mathcal{F}'+b\mathcal{F}=\rho(X+ab)\mathcal{F}+Z(1-a\rho)(r+b)>0$. The last coefficient is therefore greater than $\ell-b/2>0$. Thus $V'=0$ implies $r=0$, and $V$ is positive definite.

## 4. A logarithm with a variable scale

Throughout the remaining three cases $h>M$ and $D>mC$. In particular $g<M$, since $D>gC$ implies $ab>g(a+b+g-k)\ge g^2$. We have $\sigma<n$ and $\ell>M$.

### Case 3. The range $h\ge k$

Set $x=X/Q$, $\tau=T/Q$ and $\mathcal K(x)=\log(1+x)-x/(1+x)$. Both $x$ and $\tau$ exceed $-1$ since $Q\ge ab$ and $(T+ab)H=(r+a)(r+b)>0$. Define

```math
 G(0)=0,\qquad G'(r)=\frac{1}{(1+\tau)^2 QH},\qquad
 A(r)=\frac{\ell r}{D}-\frac{\tau}{1+\tau}.
```

Take the primitive on $r>-n$. With $F=r^2+Cr+D=H(T+Q)>0$ we obtain

```math
 A(r)=\frac{r^2[\ell(C+r)-D]}{DF},\qquad
 V=Q\mathcal{E}(1+x)+K(W-\ell)-mL\left[\frac\ell D\log Z+G(r)\right].
```

The bound $k-\ell\le\min(\sigma,M-\sigma)$ follows from $k\le a+b$ for the first term. For the second, only $\sigma>M/2$ needs checking. Then $h<2n$ and $k-\ell\le h-\ell=(h-M)(h-n)/h\le M-\sigma$. Thus

```math
 \ell(C-n)-D=M(M-\sigma)-g(k-\ell)>0.
```

It follows that $A(r)>0$ for $r\ne0$. To see $V$ is positive definite, use the identity

```math
 \frac{c_{*}}{\ell}(W-\ell)-c_{*}\log Z-G(r)
 = c_{*}\,\mathcal{E}(W/\ell)+c_{*}\log(1+r/\ell)-G(r). \tag{4}
```

For $c_{*}=\ell/D$ the derivative of the last two terms on the right, multiplied by $r(r+\ell)$, is $A(r)+\tau^2/(1+\tau)^2$. They have a strict minimum at zero. Now use $K=mL/D$.

### Dissipation

Here $0\le J/H\le g\le m$. Differentiating $V$ cancels the terms in $\mathcal{F} X$ and yields

```math
 -V'=mL\left[A(r)+\frac{(x-\tau)^2}{(1+x)(1+\tau)^2}\right]
       +mQ\frac{x^2}{1+x}-\frac JH Q(\tau-x)\mathcal K(x).
```

We have $0\le\mathcal K(x)\le x^2/(1+x)$. When $r\ge0$, also $\mathcal K(\tau)\le A(r)$. Indeed, setting $y=\ell r/D$, one gets $\tau\le y+y^2/2\le e^y-1$ by clearing denominators using

```math
 \ell^2+2\ell(\sigma+g)-2D=M^2+n^2-\sigma^2-2g(k-\ell)>0 .
```

For $x\ge\tau$ the last term of $-V'$ is nonnegative. For $x<\tau\le0$, use $\tau-x<1$ and the bound on $\mathcal K(x)$. For $0\le x<\tau$, use $\mathcal K(x)\le\mathcal K(\tau)$ and $Q(\tau-x)\le T\le L$, leaving the strictly positive square. Finally, for $x<0<\tau$ use $\tau-x\le1+\tau$, $(\tau-x)/(1+\tau)\ge -x$ and $Q\tau\le L$. The two squares then dominate the possible loss, leaving $mL A(r)$. In each case $V'\le0$ and equality requires $r=0$.

## 5. The tangent estimate for $4m<n$

In the last two cases $D>mC$ and $M<h<k$. Here $\rho=1/h$ and

```math
 M<\ell=M+n(1-M/h)<h<k\le2M,\quad
 M\le N:=\frac{r+\ell}{H}\le h,\quad \ell\le3M/2 .
```

For the lower bound on $N$ subtract $MH$ from $r+\ell$ to get $(r+n)(1-M/h)>0$. For the upper bound use $\ell<h$.

### Case 4. The range $4m<n$

Define $j=-J=g(k/h-1)\ge0$, $\delta=(1-M/h)/(M\ell)$, $w(x)=1+\delta x$ and $B_0=1-\delta D$. Since $g\le m<n/4$, we have

```math
 B_0 M\ell h=M^2h-gk(h-M)\ge M^3,\qquad
 4jh=4g(k-h)\le M^2 .
```

Hence $B_0>0$ and $4j\le B_0\ell$. For $x\ge-ab$, $\ell w(x)\ge M$. Put $f(x)=x(1-x/L)/w(x)$. Take $G(0)=0$ and $G'(r)=f'(T)/H$ on $r>-n$. Use

```math
 V=\frac{\mathcal{E}(w(X))}{\delta^2}+K\left[D(W-\ell)+\frac{jMZr^2}{2(r+\ell)}\right]
    -mL[\ell\log Z+G(r)] .
```

The following identities give $f(X)-\ell r-f'(T)(X-T)\le0$, strictly for $r\ne0$.

```math
\begin{aligned}
 f(T)+f'(T)(X-T)-f(X)&=\frac{(1/L+\delta)(X-T)^2}{w(T)^2w(X)},\\
 w(T)H^2[\ell r-f(T)]&=r^2\left[H\delta\ell(r+n)+(r+\ell)^2/L\right].
\end{aligned}
```

Taking $X=0$ gives $r(r+\ell)[\ell/(r+\ell)-G'(r)]>0$ for $r\ne0$. Thus (4) with $c_{*}=\ell$ gives positive definiteness exactly as in Case 3.

### The remaining quadratic

Write $u=r/(r+\ell)<1$ and $w=w(X)$. Differentiation gives

```math
\begin{aligned}
 V'&=mL[f(X)-\ell r-f'(T)(X-T)]+(K\mathcal{F}/w)\,\mathcal Q,\\
 \mathcal Q&=-B_0X^2+jNuX+jMw\,u(1-u/2)X-jMw\ell Nu^2 .
\end{aligned}
```

For $X\ge0$, $u\le0$, every summand is nonpositive. If $X,u\ge0$, use $N\le2M$, $w\ge1$ and $jM\delta\le B_0/4$ to get

```math
 \mathcal Q\le-\tfrac34 B_0X^2+3jMXu-jM^2\ell u^2\le0
```

by $4j\le B_0\ell$. For $X\le0$, $Mw\le N\le3Mw$ gives $(N+Mw)^2\le6MwN$. Also $-X\le ab\le\ell N$. Consequently

```math
 \mathcal Q\le-B_0X^2+j(N+Mw)Xu-\tfrac12 jMw\ell Nu^2\le0,
```

because $j^2(N+Mw)^2\le2B_0jMw\ell N$. Thus equality in $V'\le0$ forces $r=0$.

## 6. A direct quadratic bound for the last case

### Case 5. The range $n\le4m$, $M<h<k$ and $mC<D$

This is the step that avoids polynomial subdivision. Normalize a weighted sum $Y$ of the infected fractions and introduce two deviations, $w$ and $e_1$.

```math
\begin{gathered}
 Y=W/\ell,\quad w=Y-1,\quad e_1=Y-Z=v/\ell,\quad
 u=X/L,\quad U=u+\eta w,\\
 \eta=\frac{m\ell}{D},\quad q=\frac{\ell(\sigma+g)}{D},\quad B=1-q,\quad
 d_0=\frac{4(q+\eta)M}{3\ell},\quad d=\frac{d_0\ell H}{r+\ell}.
\end{gathered}
```

By (2)–(3), $Y'=\mathcal{F} X/\ell$, $Z'=\ell e_1$ and $U'=-m(u+w-Be_1)$. Choose the energy

```math
 V=\frac{U^2}{2m}+\frac{d_0\ell}{L}\mathcal{E}(Y)+\frac{\eta B}{2\ell}z^2 .
```

Here $B>0$ by the bounds below, so $V$ is nonnegative. It vanishes only if $Y=Z=1$ and $U=0$, which means $r=X=0$.

### Four uniform coefficient bounds

The entire calculation uses

```math
 0<B\le2\eta,\qquad \eta\le2q,\qquad q\le5\eta,\qquad
 |q+\eta-d|\le(q+\eta)/3 . \tag{5}
```

First,

```math
 DB=ab\frac{(h-M)(h-n)}{h^2}+g(k-\ell)>0 .
```

The fraction is at most $1/4$ because the two nonnegative factors in the numerator sum to at most $h$. Then $ab/4=Mn/4\le m\ell$ and $g(k-\ell)\le m\ell$. This proves the first inequality.

Next $\eta<1$ since $mC<D$. Also $D=h\sigma+gk\le2\ell(\sigma+g)$ implies $q\ge1/2$. For the third inequality, $\sigma+g\le n+m\le5m$. Finally, $d/(q+\eta)=4M/(3N)$ and $M\le N\le2M$ by Section 5.

### Completing the square

Substitution gives $-V'=(u+\eta w)(u+w-Be_1)-duw-\eta B(w-e_1)e_1$. An exact rearrangement gives

```math
 -V'=\left(1-\frac{B}{4\eta}\right)u^2+\eta q w^2+(q+\eta-d)uw
        +\eta B\left(e_1-w-\frac{u}{2\eta}\right)^2 .
```

By (5), $(q+\eta)^2\le9q\eta$, so the square of the mixed coefficient satisfies

```math
 (q+\eta-d)^2\le q\eta < (4\eta-B)q.
```

Thus the quadratic in $u,w$ is positive definite, and equality forces $u=w=e_1=0$. These five cases are exhaustive. Each parameter vector uses one fixed energy for the entire trajectory.

## 7. Why the energy estimates prove stability

### Attraction for every interior initial state

On the compact tail from Section 2, $V$ decreases to a finite limit. Equation (2) has bounded right hand side there, so the state is uniformly continuous. The same holds for any continuous function of the state on that compact set, including $V'$, $r'$ and $X'$.

A differentiable scalar function with a finite limit and uniformly continuous derivative has derivative tending to zero. Otherwise the derivative would keep one sign and a fixed minimum magnitude on intervals of a fixed length arbitrarily late in time. The mean value theorem would contradict convergence. Apply this observation three times.

```math
 \begin{aligned}
 V'\to0&\ \Longrightarrow\ r\to0 &&\text{by compactness and the equality condition},\\
 r'\to0&\ \Longrightarrow\ X\to0 &&\text{by }r'=HX-r(r+\ell)\text{ and }H\to1,\\
 X'\to0&\ \Longrightarrow\ Z\to1 &&\text{by }X'=mL(1-Z)+o(1).
 \end{aligned}
```

The continuous inverse from Section 1 gives convergence in the original coordinates.

### Lyapunov stability

The point $(0,0,1)$ lies in the open region $\mathcal U\cap\{T<L\}$. In any sufficiently small closed ball centered there, $V$ cannot increase along a trajectory up to its first exit. Its minimum on the boundary sphere is strictly positive by compactness. By continuity, a smaller ball has $V$ below that minimum. No trajectory starting there can reach the sphere. The change of coordinates and its inverse are continuous near the equilibrium, so this is precisely Lyapunov stability in the original variables.

## Reproduction

| Mathematical step | Lean declarations |
|---|---|
| Global forward solutions | [`original_flow`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3685), [`forward_exists`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3785), [`forward_unique`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3809) |
| Equilibrium and reconstruction | [`exists_coeff`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L552), [`endemic`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L704), [`return_GAS`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L771) |
| Confinement | [`lower_S`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L989), [`H_floor`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1340), [`persistence`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1506), [`confined`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1546) |
| Cases 1 and 2 | [`filterEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L2196), [`specialEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L2230), [`kineticEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L2380) |
| Cases 3, 4 and 5 | [`scaleEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3411), [`lowEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3287), [`highEnergy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L2454) |
| Stability and convergence | [`stability`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1562), [`converge`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1622) |
| Conclusion | [`exists_energy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3452), [`stability_of_energy`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L1698), [`proof`](https://github.com/0thomas/left-to-solve-biology/blob/51fa2e1f95d30f9e0a250075b3309c216386d4da/proofs/sairs-global-stability-conjecture.lean#L3825) |

In a checkout of the biology repository at proof commit `51fa2e1f95d30f9e0a250075b3309c216386d4da`, using the pinned Lean and Mathlib 4.33.1 dependencies, the local checks were

```sh
lake build 'Statements.«sairs-global-stability-conjecture»'
python3 -I tools/guard.py Statements/sairs-global-stability-conjecture.lean
python3 -I tools/guard.py proofs/sairs-global-stability-conjecture.lean
```

The first guard checks that the proposed statement compiles. The second checks that the proof has precisely that type with axioms `propext`, `Classical.choice` and `Quot.sound`. The only `sorry` is the required placeholder in the proposed statement, whose separate commit is `5699695aa316ad98d177f0def69e4b07cf7e3a9f`. It is absent from both the proof and the standalone source generated below.

### Independent formulation of the domain

The supplement uses the full vector derivative, assumes only that the solution starts inside the simplex and proves that every such solution stays inside it. All eight rates start as arbitrary reals. For nonnegative rates with positive denominators and $R_0>1$, `all_parameters` identifies the exact condition for a positive equilibrium and proves the full conclusion whenever one exists.

For example, with $\mu=\nu=\gamma=\alpha=\delta_A=\delta_I=1$ and $(\beta_A,\beta_I)=(6,2)$ we obtain $R_0=14/9$. The supplement checks two transmission endpoints with zero turnover and two ways to lose an interior equilibrium with $R_0=2$. All these checks use rational examples in Lean.

To reproduce the standalone version, save the two code blocks below as `assemble_standalone.py` and `Scope.lean` in the checkout root. The script generates `SAIRS.lean` there from the two review files. It writes the actual theorem type where the submitted proof refers to the statement. With the imported Mathlib modules built, use

```sh
python3 -I assemble_standalone.py
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o SAIRS.olean SAIRS.lean
lake env bash -c 'LEAN_PATH="$PWD:$LEAN_PATH" lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o Scope.olean Scope.lean'
lake env bash -c 'LEAN_PATH="$PWD:$LEAN_PATH" leanchecker --verbose SAIRS Scope'
```

<details>
<summary>Assemble the standalone proof in Python 3.9 or later</summary>

```python
"""Make a standalone file using the literal type of the proposed statement."""
from hashlib import sha256
from pathlib import Path
import re

root = Path(__file__).resolve().parent
pid = "sairs-global-stability-conjecture"
namespace = "Bio.sairs_global_stability_conjecture"
statement = (root / "Statements" / f"{pid}.lean").read_text(encoding="utf-8")
proof = (root / "proofs" / f"{pid}.lean").read_text(encoding="utf-8")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def body(s):
    return re.sub(r"^import .+$", "", s, flags=re.M).strip()


imports = set(re.findall(r"^import .+$", statement + proof, flags=re.M))
imports.remove(f"import Statements.«{pid}»")
require(all(i.startswith("import Mathlib.") for i in imports), "Unexpected import")
s = body(statement)
p = body(proof)
target = re.search(
    r"/-- Ottaviano, Sensi and Sottile, Conjecture 15\. -/\n"
    r"theorem statement :[\s\S]+? := by\n  sorry",
    s,
)
require(target is not None, "Missing theorem statement")
target = target.group()
header = f"theorem proof : type_of% @_root_.{namespace}.statement := by"
require(p.count(header) == 1, "The proof does not use the expected target")
require(s.count("sorry") == 1, "Expected a single statement placeholder")
s = s.replace(target + "\n\n", "")
literal = target.replace("theorem statement :", "theorem proof :").removesuffix("\n  sorry")
p = p.replace(header, literal)
merged = "\n".join(sorted(imports)) + "\n\n" + s + "\n\n" + p
merged += f"\n\n#print axioms {namespace}.proof\n"
expected = "de7a8e02d8414c29d2dde559003d3008b2d8726f4ab10b988e9854836e870bc7"
require(sha256(merged.encode("utf-8")).hexdigest() == expected, "Source mismatch")
with (root / "SAIRS.lean").open("xb") as dest:
    dest.write(merged.encode("utf-8"))
print("SAIRS.lean", expected)
```

</details>

<details>
<summary>Scope.lean with the unrestricted initial-value formulation and examples</summary>

```lean
import SAIRS

/-!
# A second formulation of Conjecture 15

A trajectory is required to start in the open simplex. Its later values are
unrestricted in the definition. The derivative is a single vector equation.
The parameters below are eight arbitrary real numbers. For nonnegative rates,
a defined threshold and R₀ > 1, the last theorem characterizes exactly when
an interior equilibrium exists and proves its global asymptotic stability.
-/

noncomputable section
namespace SAIRSReview

open Filter Set Topology Metric
open Bio.sairs_global_stability_conjecture

abbrev Point := ℝ × ℝ × ℝ × ℝ

def Inside (x : Point) : Prop :=
  0 < x.1 ∧ 0 < x.2.1 ∧ 0 < x.2.2.1 ∧ 0 < x.2.2.2 ∧
  x.1 + x.2.1 + x.2.2.1 + x.2.2.2 = 1

def Trajectory (F : Point → Point) (y : ℝ → Point) : Prop :=
  Inside (y 0) ∧ ContinuousOn y (Ici 0) ∧ ∀ t > 0, HasDerivAt y (F (y t)) t

def Equilibrium (F : Point → Point) (e : Point) : Prop := Inside e ∧ F e = 0

def Conclusion (F : Point → Point) : Prop :=
  (∀ x, Inside x → ∃ y : ℝ → Point, y 0 = x ∧ Trajectory F y ∧
      ∀ z, z 0 = x → Trajectory F z → ∀ t ≥ 0, y t = z t) ∧
  (∀ y, Trajectory F y → ∀ t ≥ 0, Inside (y t)) ∧
  ∃ e, Equilibrium F e ∧ (∀ x, Equilibrium F x → x = e) ∧
    (∀ y, Trajectory F y → Tendsto y atTop (𝓝 e)) ∧
    (∀ ε > 0, ∃ δ > 0, ∀ y, Trajectory F y → dist (y 0) e < δ →
      ∀ t ≥ 0, dist (y t) e < ε)

theorem from_components {q : Rates} {y : ℝ → Point} (hy : q.Solves y) :
    Trajectory q.field y := by
  refine ⟨hy.2.1 0 le_rfl, hy.1, fun t ht => ?_⟩
  obtain ⟨hS,hA,hI,hR⟩ := hy.2.2 t ht
  exact hS.prodMk (hA.prodMk (hI.prodMk hR))

theorem right {q : Rates} {y : ℝ → Point} (hy : Trajectory q.field y) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivWithinAt y (q.field (y t)) (Ici t) t := by
  have hd : ContDiff ℝ 1 q.field := by unfold Rates.field; fun_prop
  apply hasDerivWithinAt_Ici_of_tendsto_deriv (s := Ioi t)
  · exact fun s hs => (hy.2.2 s (lt_of_le_of_lt ht hs)).differentiableAt.differentiableWithinAt
  · exact (hy.2.1 t ht).mono (Ioi_subset_Ici_iff.mpr ht)
  · exact self_mem_nhdsWithin
  · have hc : ContinuousWithinAt y (Ioi t) t := (hy.2.1 t ht).mono (Ioi_subset_Ici_iff.mpr ht)
    apply (hd.continuous.continuousAt.tendsto.comp hc).congr'
    filter_upwards [self_mem_nhdsWithin] with s hs
    exact (hy.2.2 s (lt_of_le_of_lt ht hs)).deriv.symm

/-- On each bounded time interval a common compact ball contains both images.
The polynomial vector field is Lipschitz there. Neither path is assumed bounded
on the entire half-line or assumed to stay in the simplex. -/
theorem ambient_unique {q : Rates} {y z : ℝ → Point}
    (hy : Trajectory q.field y) (hz : Trajectory q.field z) (h0 : y 0 = z 0)
    (T : ℝ) (hT : 0 ≤ T) : y T = z T := by
  have cy : ContinuousOn y (Icc 0 T) := hy.2.1.mono Icc_subset_Ici_self
  have cz : ContinuousOn z (Icc 0 T) := hz.2.1.mono Icc_subset_Ici_self
  obtain ⟨A,hA⟩ := isCompact_Icc.exists_bound_of_continuousOn cy
  obtain ⟨B,hB⟩ := isCompact_Icc.exists_bound_of_continuousOn cz
  have hd : ContDiff ℝ 1 q.field := by unfold Rates.field; fun_prop
  obtain ⟨K,hK⟩ := hd.contDiffOn.exists_lipschitzOnWith one_ne_zero
    (convex_closedBall (0 : Point) (max A B)) (isCompact_closedBall _ _)
  have by' (t : ℝ) (ht : t ∈ Ico 0 T) : y t ∈ closedBall (0 : Point) (max A B) := by
    rw [mem_closedBall, dist_zero_right]
    exact (hA _ ⟨ht.1,ht.2.le⟩).trans (le_max_left _ _)
  have bz (t : ℝ) (ht : t ∈ Ico 0 T) : z t ∈ closedBall (0 : Point) (max A B) := by
    rw [mem_closedBall, dist_zero_right]
    exact (hB _ ⟨ht.1,ht.2.le⟩).trans (le_max_right _ _)
  exact ODE_solution_unique_of_mem_Icc_right
    (v := fun _ => q.field) (s := fun _ => closedBall (0 : Point) (max A B))
    (fun _ _ => hK) cy (fun t ht => right hy t ht.1) by'
    cz (fun t ht => right hz t ht.1) bz h0 (show T ∈ Icc 0 T from ⟨hT,le_rfl⟩)

/-- The initial-state-only and invariant-interior formulations agree. -/
theorem same_paths (q : Rates) (y : ℝ → Point) : Trajectory q.field y ↔ q.Solves y := by
  refine ⟨fun hy => ?_, from_components⟩
  obtain ⟨z,hz0,hz⟩ := q.forward_exists (y 0) hy.1
  refine ⟨hy.2.1,fun t ht => ?_,fun t ht => Rates.projD (hy.2.2 t ht)⟩
  rw [← ambient_unique (from_components hz) hy hz0 t ht]
  exact hz.2.1 t ht

theorem conclusion_of_rates (q : Rates) (h0 : 1 < q.R0) : Conclusion q.field := by
  obtain ⟨hs,e,he,hu,hstable,hlimit⟩ := Bio.sairs_global_stability_conjecture.proof q h0
  refine ⟨?_,fun y hy => ((same_paths q y).mp hy).2.1,e,he,hu,?_,?_⟩
  · intro x hx
    obtain ⟨y,h0',hy,huniq⟩ := hs x hx
    exact ⟨y,h0',from_components hy,fun z hz h => huniq z hz ((same_paths q z).mp h)⟩
  · exact fun y hy => hlimit y ((same_paths q y).mp hy)
  · intro ε hε
    obtain ⟨δ,hδ,hr⟩ := hstable ε hε
    exact ⟨δ,hδ,fun y hy => hr y ((same_paths q y).mp hy)⟩

/-- Eight unrestricted real coefficients, in the order used in system (1). -/
structure Parameters where
  μ : ℝ
  ν : ℝ
  γ : ℝ
  α : ℝ
  δA : ℝ
  δI : ℝ
  βA : ℝ
  βI : ℝ

namespace Parameters

def Nonnegative (p : Parameters) : Prop :=
  0 ≤ p.μ ∧ 0 ≤ p.ν ∧ 0 ≤ p.γ ∧ 0 ≤ p.α ∧ 0 ≤ p.δA ∧ 0 ≤ p.δI ∧ 0 ≤ p.βA ∧ 0 ≤ p.βI

def Defined (p : Parameters) : Prop :=
  0 < p.δI + p.μ ∧ 0 < p.α + p.δA + p.μ ∧ 0 < p.ν + p.γ + p.μ

def reproduction (p : Parameters) : ℝ :=
  (p.βA + (p.α*p.βI)/(p.δI+p.μ)) * (p.γ+p.μ) /
   ((p.α+p.δA+p.μ)*(p.ν+p.γ+p.μ))

def ODE (p : Parameters) (x : Point) : Point :=
  let (S,A,I,R) := x
  (p.μ - (p.βA*A+p.βI*I)*S - (p.μ+p.ν)*S + p.γ*R,
   (p.βA*A+p.βI*I)*S - (p.α+p.δA+p.μ)*A,
   p.α*A - (p.δI+p.μ)*I,
   p.δA*A + p.δI*I + p.ν*S - (p.γ+p.μ)*R)

/-- Replenishment and at least one source of transmission follow from R₀ > 1. -/
theorem implied (p : Parameters) (hn : p.Nonnegative) (ht : 1 < p.reproduction) :
    0 < p.βA + p.βI ∧ 0 < p.γ + p.μ := by
  obtain ⟨hμ,_,hγ,_,_,_,hA,hI⟩ := hn
  unfold reproduction at ht
  constructor
  · by_contra! h
    have eA : p.βA = 0 := by linarith
    have eI : p.βI = 0 := by linarith
    norm_num [eA,eI] at ht
  · by_contra! h
    have he : p.γ + p.μ = 0 := by linarith
    norm_num [he] at ht

theorem necessary (p : Parameters) (hn : p.Nonnegative) (hd : p.Defined)
    (ht : 1 < p.reproduction) (e : Point) (he : Equilibrium p.ODE e) :
    0 < p.α ∧ 0 < p.δA + p.δI + p.ν := by
  have hg := (p.implied hn ht).2
  obtain ⟨_,hν,_,hα,hδA,hδI,_,_⟩ := hn
  obtain ⟨⟨_,ha,hi,hr,_⟩,hf⟩ := he
  have fi : p.α * e.2.1 - (p.δI+p.μ) * e.2.2.1 = 0 :=
    congrArg (fun z : Point => z.2.2.1) hf
  have fr : p.δA*e.2.1 + p.δI*e.2.2.1 + p.ν*e.1 - (p.γ+p.μ)*e.2.2.2 = 0 :=
    congrArg (fun z : Point => z.2.2.2) hf
  constructor
  · exact pos_of_mul_pos_left (by rw [sub_eq_zero.mp fi]; exact mul_pos hd.1 hi) ha.le
  · by_contra! h
    have hzA : p.δA = 0 := by linarith
    have hzI : p.δI = 0 := by linarith
    have hzν : p.ν = 0 := by linarith
    rw [hzA,hzI,hzν,zero_mul,zero_mul,zero_mul] at fr
    linarith [mul_pos hg hr]

theorem sufficient (p : Parameters) (hn : p.Nonnegative) (hd : p.Defined)
    (ht : 1 < p.reproduction) (hα : 0 < p.α) (hR : 0 < p.δA+p.δI+p.ν) :
    Conclusion p.ODE := by
  obtain ⟨hβ,hg⟩ := p.implied hn ht
  obtain ⟨hμ,hν,hγ,_,hδA,hδI,hβA,hβI⟩ := hn
  let q : Rates := ⟨p.μ,p.ν,p.γ,p.α,p.δA,p.δI,p.βA,p.βI,
    hμ,hν,hγ,hα,hδA,hδI,hβA,hβI,hβ,hd.1,hg,hR⟩
  have h : q.R0 = p.reproduction := by
    simp only [Rates.R0, q, reproduction, mul_div_assoc]
  have he : q.field = p.ODE := by
    funext x
    rcases x with ⟨S,A,I,R⟩
    rfl
  rw [← he]
  exact conclusion_of_rates q (h.symm ▸ ht)

/-- Every nonnegative parameter vector with a defined R₀ > 1 is covered.
Exactly the two displayed conditions distinguish the cases admitting a positive
equilibrium. Whenever one exists, the full conclusion follows. -/
theorem all_parameters (p : Parameters) (hn : p.Nonnegative) (hd : p.Defined)
    (ht : 1 < p.reproduction) :
    ((∃ e, Equilibrium p.ODE e) ↔ (0 < p.α ∧ 0 < p.δA + p.δI + p.ν)) ∧
    ((∃ e, Equilibrium p.ODE e) → Conclusion p.ODE) := by
  have h : (∃ e, Equilibrium p.ODE e) → 0 < p.α ∧ 0 < p.δA + p.δI + p.ν := by
    rintro ⟨e,he⟩
    exact p.necessary hn hd ht e he
  refine ⟨⟨h,?_⟩, fun he => p.sufficient hn hd ht (h he).1 (h he).2⟩
  rintro ⟨ha,hr⟩
  obtain ⟨_,_,e,he,_⟩ := p.sufficient hn hd ht ha hr
  exact ⟨e,he⟩

end Parameters

/- Exact examples on both sides of the boundary. -/
open Parameters

example : Inside (1/4, 1/4, 1/4, 1/4) := by norm_num [Inside]

theorem ordinary :
    let p : Parameters := ⟨1,1,1,1,1,1,6,2⟩
    p.δI < p.βA ∧ p.reproduction = 14/9 ∧ Conclusion p.ODE := by
  intro p
  refine ⟨?_,?_,p.sufficient ?_ ?_ ?_ ?_ ?_⟩ <;> norm_num [p,Nonnegative,Defined,reproduction]

theorem endpoint_A :
    let p : Parameters := ⟨0,0,1,1,0,1,2,0⟩
    p.reproduction = 2 ∧ Conclusion p.ODE := by
  intro p
  refine ⟨?_,p.sufficient ?_ ?_ ?_ ?_ ?_⟩ <;> norm_num [p,Nonnegative,Defined,reproduction]

theorem endpoint_I :
    let p : Parameters := ⟨0,0,1,1,0,1,0,2⟩
    p.reproduction = 2 ∧ Conclusion p.ODE := by
  intro p
  refine ⟨?_,p.sufficient ?_ ?_ ?_ ?_ ?_⟩ <;> norm_num [p,Nonnegative,Defined,reproduction]

theorem no_progression :
    let p : Parameters := ⟨1,0,0,0,1,1,4,1⟩
    p.reproduction = 2 ∧ ¬ ∃ e, Equilibrium p.ODE e := by
  intro p
  have hc := (p.all_parameters (by norm_num [p,Nonnegative]) (by norm_num [p,Defined])
    (by norm_num [p,reproduction])).1
  rw [hc]
  norm_num [p,reproduction]

theorem no_inflow_R :
    let p : Parameters := ⟨1,0,0,1,0,0,3,1⟩
    p.reproduction = 2 ∧ ¬ ∃ e, Equilibrium p.ODE e := by
  intro p
  have hc := (p.all_parameters (by norm_num [p,Nonnegative]) (by norm_num [p,Defined])
    (by norm_num [p,reproduction])).1
  rw [hc]
  norm_num [p,reproduction]

end SAIRSReview
end

#print axioms SAIRSReview.same_paths
#print axioms SAIRSReview.Parameters.all_parameters
#print axioms SAIRSReview.ordinary
#print axioms SAIRSReview.endpoint_A
#print axioms SAIRSReview.endpoint_I
#print axioms SAIRSReview.no_progression
#print axioms SAIRSReview.no_inflow_R

```

</details>
