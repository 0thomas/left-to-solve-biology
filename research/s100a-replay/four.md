# A short obstruction on the final H sets

Consider a fixed assignment of all H and the nine Q residues to distinct sites. Write K for those 64 sites and N(v) for the four neighbors of v. Define R₀(v) = {v}. To get Rₜ₊₁(v), take all neighbors of Rₜ(v) and remove K. This permits an ordinary P to revisit a site. The set is therefore an upper bound on endpoints after t+1 ordinary steps in a real fold.

Only four ordinary P positions enter the following test. The sequence has P6 just before H7, P96 just before H97, and exactly five P between H10 and H16. With vᵢ the site of Hᵢ, the possible sites lie in the following sets.

| Position | Upper bound on its possible sites |
| --- | --- |
| P6 | N(v₇) ∖ K |
| P96 | N(v₉₇) ∖ K |
| P12 | R₂(v₁₀) ∩ R₄(v₁₆) |
| P14 | R₄(v₁₀) ∩ R₂(v₁₆) |

If two sets are the **same singleton**, the corresponding positions must coincide. That violates self-avoidance. None of the other ordinary P runs needs to be routed to prove this contradiction. The [short log](records/four.txt) uses columns *layout, assignment, first P index, second P index, x, y*. All indices and layout numbers start at one. Coordinates start at zero and use the masks in [cores.txt](records/cores.txt). Each line gives one obstruction.

## Independent enumeration of assignments

`python3 -I four.py < records/cores.txt` uses only the standard library. It checks the supplied H sets. Their completeness depends on the earlier enumeration.

The normal [end search](endcheck.py) chooses Q locations and pairs their flanks in advance, then assigns H and solves ordinary paths. [This checker](four.py) instead starts with the 64 labeled positions simultaneously. Each H may use any H site of its color. Each Q may use any vacancy touching two or more H, on its own color. Sites that lack the required number of neighboring H, potential Q or vacancies are removed. Every H must be taken. If the number of possible Q on a color equals demand, all those sites must also be taken.

The domains only shrink. Each fixed site is removed from all other domains. If one position is the only remaining owner of two required sites, that is impossible. If it is the only owner of one, it must use that site. A set of marked positions, grouped here by color and role, must have at least that many distinct available sites. Between successive marks, propagate the exact number of ordinary steps through sites outside the compulsory and fixed marks, then take one final adjacent step. For three successive marks with no intervening ordinary positions, the middle one needs two distinct neighbors. These are all necessary conditions. At a fixed point, branch over every site of a smallest nonsingleton domain. A complete assignment also needs an unmarked neighbor of H7.

The integer masks have a stride of 64 and a margin of 13. The input is checked to fit in 21 columns by 20 rows. Each Q is inside the H box. The longest ordinary gap has 11 ordinary positions and one last edge. Thus no expansion reaches a row boundary in the integer representation. Negative integer complements occur only when intersecting with finite masks.

`python3 compare.py < records/cores.txt` also checks the published 48-contact control, and requires the two enumerations to have no duplicate assignments and to produce exactly the same sets of 64-tuples on every supplied layout. Assignment order can differ between the two logs. The full routing check and this local obstruction are separate checks on the same fixed H sets.
