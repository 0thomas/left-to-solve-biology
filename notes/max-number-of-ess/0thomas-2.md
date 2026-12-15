# A hand proof of the 168,000 count

For the 30-strategy game in [candidate 10516](https://github.com/0thomas/left-to-solve-biology/tree/fcb5776f8d866a3d42cdc982612ab34ae38c1e8e/evidence/max-number-of-ess/0thomas-2), index the strategies by a $3\times10$ grid. Set
$$A_{ij,kl}=[(i,j)=(k,l)]-10[i=k]-10[j=l].$$
Write $R_i,C_j$ for row and column sums of a probability table $x$. Then
$$f(x)=x^TAx=\sum x_{ij}^2-10\sum R_i^2-10\sum C_j^2.$$
We count strict local maxima on the simplex. This uses the grid idea of [jaykobdetar-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).

## Only four support shapes are possible

At a strict maximum the payoffs $x_{ij}-10R_i-10C_j$ are equal to $v=f(x)$ on the support and at most $v$ elsewhere. The form must be negative definite on the tangent space to the support face, since a nonnegative value on a nonzero tangent would contradict strictness by the second-order expansion. Thus there is at most one stationary point in the affine span of any face admitting a strict maximum.

Since $\sum x_{ij}^2\le\sum C_j^2$, we have $v\le-10/3-9/10$. An empty column would give a payoff at least $-10/3$ in the lightest row. An empty row would give at least $-1$ in the lightest column. Both are impossible.

The bipartite graph of occupied cells is a forest. On a cycle, alternating increments $+1,-1$ preserve all row and column sums and give a positive second variation. Hence there are at most 12 occupied cells.

Let $c=\min C_j>0$, $\alpha_i=-v-10R_i$. On occupied cells $\alpha_i=10C_j-x_{ij}\ge9C_j$. On all cells $\alpha_i\le10C_j$. Thus $9c\le\alpha_i\le10c$, every $C_j\le10c/9$, and any two row sums differ by at most $c/10$. A row with four singleton columns would force total mass at least $(4+3.9+3.9)c>100c/9$, impossible. Each row has at most three singletons.

There must be one triple column, one pair column or two distinct pair columns. A repeated pair would be a cycle. The first two cases have three singletons per row. With two pairs the singleton counts are $2,3,3$ in some order. The common row of the pairs is called the center.

## Two exclusions

* With just one pair, symmetry and uniqueness force equal pair entries $a$. Let $b$ be a singleton in either paired row and $d$ a singleton of the remaining row. Equal payoffs give $9b=19a$ and $39d=39b+10a$. The missing entry of the pair requires $9d\le20a$, a contradiction.
* If the center has three singletons, order the rows as center, two-singleton leaf, three-singleton leaf. The two pair columns $(-251073,319887,0)$ and $(282627,0,-160443)$ with singleton entries $104357,40917,153587$ respectively have common supported payoff $-4385463$ by substitution. Their total is $1046664$. After normalization this is a stationary point in the affine span with negative entries. If a strict maximum existed on this support it would have to equal that point.

## Two constructions

In each row of the following table, normalize the specified weights by their total. The payoff and smallest outside payoff gap are given before normalization.

| Support | Shared columns | Singleton weights by row | Total | Payoff | Gap |
|---|---|---|---:|---:|---:|
| Triple | $(9,9,9)$ | $29,29,29$ | 288 | $-1221$ | 29 |
| Two pairs, center first with two singletons | $(1359,459,0),(1359,0,459)$ | $1869,1969,1969$ | 19188 | $-81381$ | 459 |

For a variation $z$ on these supports write $r_i,s_j$ for its row and column sums and $y$ for its singleton entries. For the triple, its entry in each row is $r_i$ minus three singleton variations. Cauchy–Schwarz gives $\sum z^2\le4\sum r_i^2+5\sum y^2$.

For the pair case let $u$ be a leaf entry in a shared column with sum $s$. Again $u^2\le4(r_i^2+\sum_{\text{leaf }i} y^2)$. Also
$$u^2+(s-u)^2\le (13/6)u^2+7s^2.$$
Adding over both leaves and including the singleton entries gives
$$\sum z^2\le(26/3)\sum r_i^2+(29/3)\sum y^2+7\sum_{\rm pairs}s_j^2.$$
Both estimates give $z^TAz<0$ for every nonzero supported variation, since each $y$ is a column sum and if all sums vanish the estimates force $z=0$. Thus each point strictly maximizes on its face. The strict outside gaps ensure strictness on the whole simplex by the negative first derivative toward outside mass, uniformly in a neighborhood on the face.

The two counts are $10!/(3!)^3=16800$ and $3\cdot10!/(2!3!3!)=151200$, with the factor three choosing the center. Hence $U(A)=168000$. In particular $168000^{24}>15120^{30}$, which meets the stated benchmark. This does not identify the optimum over 30-strategy games or the best asymptotic growth rate.
