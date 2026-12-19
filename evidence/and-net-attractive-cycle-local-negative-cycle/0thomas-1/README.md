# A two-input counterexample with sharp degree bounds

**No.** An AND-net can have an attractive cycle and no local negative cycle
even when every rule has two inputs and each variable feeds at most three
rules. Both maximum degrees are as small as possible. The certified interval
`["0","0"]` is the truth indicator of the universal implication in the
[problem](https://lefttosolve.com/biology/p/and-net-attractive-cycle-local-negative-cycle).
The degree bounds have a separate proof below.

[PR #56](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56)
by jaykobdetar gives the earlier negative answer. I started from the sparsest
member of woud420's [PR #318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/318)
(desk candidate #2600) and split each three-input rule by introducing a new
coordinate y. Splitting changes the asynchronous dynamics, so the new orbit
and every local graph are checked from scratch. The 16-variable example in
[PR #587](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/587)
uses different rules with up to three inputs. I make no claim of minimum
dimension under the two-input restriction.

## Witness

Use four blocks indexed modulo four. All right-hand sides use the current
state. Each prime denotes one component of the Boolean map.

    xᵢ′ = ¬aᵢ₊₂ ∧ ¬bᵢ₊₂
    yᵢ′ =  xᵢ   ∧ ¬bᵢ₊₁
    aᵢ′ =  yᵢ   ∧ ¬aᵢ₊₂
    bᵢ′ =  aᵢ   ∧ ¬xᵢ₊₂

Start with x₀, y₀, a₀, b₀ and x₃ equal to one, all others zero. For
i = 1, 2, 3, 0 in that order, the unique updates are

    +xᵢ, +yᵢ, +aᵢ, −xᵢ₊₂, +bᵢ, −yᵢ₋₁, −aᵢ₋₁, −bᵢ₋₁.

Here + sets a bit to one and − clears it. The 32 distinct states are listed
in `ORBIT` in run.py, with bits 4i through 4i+3 in the order x, y, a, b.
All 16 variables move twice. The signed interaction graph has in-degree
two everywhere and out-degrees 2, 1, 3, 2 respectively in each block.

## Exact verification

Run `python3 -I run.py`. The program uses only the standard library and takes
a few seconds on one core. All arithmetic is on integers or Booleans. There
is no numerical tolerance, sampling or search cutoff.

1. Check the two distinct literals in each row and count uses of each input.
   Construct the full truth table. On every listed state, including the last,
   the output must be the next listed state and differ in exactly one bit.
   This checks uniqueness of the asynchronous update as well as closure.
2. At every one of the 65,536 states, test each input at zero and at one
   while holding all other inputs fixed. A changed output gives an arc.
   A change from one to zero gives it negative sign. Also check the absence
   of fixed points, which is an additional property of this example.
3. Compute directed reachability by transitive closure. Keep each arc whose
   head can reach its tail. These are precisely the arcs within strongly
   connected components. Assign a Boolean color to each vertex, requiring
   equal colors along positive arcs and opposite colors along negative arcs.
   A consistent coloring makes every directed cycle positive by cancellation.
   The program checks every such constraint in every local graph. Controls
   include a negative loop, a signed permutation and an acyclic graph with
   paths of different signs.

## Why the example works, without enumeration

Fix a single state. An arc into a conjunction is active exactly when the
other literal is true. In the global graph, positive arcs stay in one block.
Negative arcs move by two blocks except for the arcs bᵢ₊₁ → yᵢ, which move
by minus one. Call the latter *steps* for this argument. Any closed walk
without steps has an even number of moves by two and hence positive sign.

Suppose a local closed walk contains a step into yᵢ. It must next go to aᵢ.
These two arcs require xᵢ = 1 and aᵢ₊₂ = 0, respectively. Neither incoming
arc of bᵢ₊₂ can then be active. Indeed, the arc from aᵢ₊₂ needs xᵢ = 0,
and the arc from xᵢ needs aᵢ₊₂ = 1. Until the next step the walk stays in
blocks i and i+2. Thus the next step must leave from bᵢ. Between consecutive
steps there are evenly many moves by two. Successive step destinations
decrease by one modulo four, so the number of steps in the closed walk is
a multiple of four. Its sign is positive again.

## Why both degree bounds are sharp

Consider an arbitrary AND-net with an attractive cycle. Extend its sequence
of coordinate flips periodically. Take a shortest positive gap d between
two occurrences of the same coordinate and write the corresponding events
as v₀, …, v_d, with v_d = v₀. The first d coordinates are distinct by
minimality. Write sₖ for the state just before event k and εₖ in {−1,+1}
for the direction of that flip. Attractiveness gives f(sₖ) = sₖ₊₁.

For 0 ≤ k < d, changing the single input vₖ between sₖ and sₖ₊₁ changes
output vₖ₊₁ in direction εₖ₊₁. Thus vₖ → vₖ₊₁ has sign εₖ εₖ₊₁.
These edges form a negative simple cycle since ε_d = −ε₀. This also covers
d = 1, a negative loop.

To realize all these arcs at one state, satisfy all the literals in each
cycle row except the incoming cycle literal. Each of these side literals
is true at the corresponding sₖ because that arc is active there. Inputs
outside the cycle are constant throughout the chosen gap, so their demands
are consistent. If every vertex feeds at most two rows, every cycle vertex
already uses one outgoing arc on the cycle and can occur as a side input
in at most one cycle row. Its demands are consistent too. The simultaneous
assignment therefore realizes a local negative cycle. If each row instead
has at most one input, there are no side demands at all and the same
conclusion holds. Consequently any counterexample needs maximum in-degree
at least two and maximum out-degree at least three. The example attains both.

## Extension to larger dimensions

The same upper bounds hold with all coordinates moving in every dimension
n ≥ 16. Replace the unique use of y₀ in the a₀ rule by a chain of n−16
positive copies of y₀ feeding a₀. Begin with the chain equal to y₀. Whenever
y₀ flips, only the first copy becomes unstable. The update passes along the
chain, then reaches a₀. All other updates are unchanged. This inserts two
flips per added bit and yields a cycle of length 2n.

Any local negative cycle in the expansion would contract to one in the
original graph. Evaluate the original state with y₀ set to the last copy's
value and all other original bits unchanged. Only the a₀ row reads y₀,
so all old arc tests agree under this substitution. A cycle using a copy
must traverse the entire positive chain. Contracting it preserves the sign,
which gives a contradiction. This extension and the degree lower bounds
are mathematical arguments. The program certifies the 16-bit instance.
