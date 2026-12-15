# A 15-strategy game with exactly 375 ESSs

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), the symmetric integer payoff matrix A in `run.py` has **exactly 375** distinct strict local maxima on the standard simplex. The interval [375,375] encloses **U(A) for this displayed game**. In particular **U₁₅ ≥ 375**. This improves the 360 in Bomze, Schachinger and Ullrich and the 374 in [mrcoven94-18, PR 896](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896). This addresses the secondary finite-order target. The optimum over all 15-strategy matrices and the growth constant remain separate questions.

## Reproduction

Run `python3 -I run.py` with Python 3.12. All inputs are literal integers in the file. The computation takes a few seconds on one core. Bit i of a mask refers to row i of A, counting from zero. The program enumerates every nonempty support, compares the full sorted list of surviving masks against the 375 supplied seven-element masks, and prints the exact count twice as the interval endpoints.

| First decisive test | Supports |
| --- | ---: |
| Projected negative Hessian fails positive definiteness | 17,125 |
| Stationary point fails strict positivity | 11,478 |
| Some outside payoff exceeds the common payoff | 3,789 |
| Strict local maximum | 375 |
| **Total** | **32,767** |

No undecided outside ties remain. A tie after all necessary tests would stop the program without any claimed interval.

## Construction and credit

I started from the 374 masks of mrcoven94-18, which in turn build on woud420-5. Take the six-element mask 8932 and toggle all nine seven-element supersets. The four masks 8933, 8934, 8940 and 8948 leave. The five masks 9188, 9956, 10980, 13028 and 25316 enter. The resulting family is listed in full.

I searched for a new payoff matrix by fitting a section of the simplex. I initialized a matrix G with six columns from the negative eigenspace of the previous payoff and used a symmetric residual reward R. For each desired support S I solved for a vector X supported there with sum one and GᵀX = 0. For every directed pair of such supports differing by a single exchange, with vectors X and Y, I penalized shortfalls in the masses and in (X−Y)ᵀRX / ‖X−Y‖. I then tried integer roundings of positive multiples of −J−GGᵀ+εR, with J the all-ones matrix. This numerical search only supplied the input. The verification below uses neither floating point nor earlier submissions.

## Proof of the exact count

Write f(x) = xᵀAx. At a local maximum of support S, x is in the relative interior of its face. Choose its last index b and let E have columns eᵢ−e_b for the other indices. In coordinates x = e_b + Eu, stationarity is

    H u = Eᵀ A e_b,       H = −Eᵀ A E.

At a strict maximum H must be positive definite. Otherwise a nonzero direction in the face has nonnegative second derivative, and with zero first derivative this quadratic cannot have a strict maximum. For positive definite H there is at most one stationary point. The empty system on a singleton face has determinant one.

The program applies fraction-free Bareiss elimination to the augmented system. After eliminating j columns the trailing entries are minors bordered onto the first j rows and columns. This follows by the two-row, two-column determinant identity, dividing by the preceding leading determinant. In particular the pivots are successive leading principal determinants of H. By Sylvester's criterion the first nonpositive pivot excludes that support, and all divisions use positive divisors with checked zero remainder. Once the pivots pass, back substitution scaled by d = det H gives the integer vector z = dx by Cramer's rule. Any nonpositive coordinate in S excludes its relative interior. All arithmetic is on arbitrary-precision integers.

The program checks that z sums to d and that w = Az is constant on S. Thus (x,v) = (z/d,w_b/d) solves the face system uniquely. An outside wⱼ > w_b gives a feasible positive derivative towards eⱼ. After excluding such points the program requires wⱼ < w_b for every outside index.

For sufficiency, positive definiteness gives a strict maximum on the face. Write a nearby point with outside mass t > 0 as (1−t)p + tq, where p is on that face and q on the complementary face. The linear coefficient in t is 2(qᵀAp−pᵀAp), uniformly negative for p near x by the strict outside gaps at x and finiteness of the outside vertices. The quadratic coefficient is uniformly bounded on the product of faces. Small positive t therefore decreases the value from f(p) ≤ f(x). This proves strict local maximality on the whole simplex. Distinct supports give distinct maxima, and the exhaustive necessary tests exclude any others.
