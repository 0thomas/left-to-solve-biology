# Forced coincidences on the final H sets

Fix a placement of the 55 H and the nine Q. Call their sites K. Write vᵢ for the site at sequence position i. Starting with R₀(v) = {v}, obtain Rₜ₊₁(v) by taking all neighbors of Rₜ(v) and removing K. This rule allows ordinary P residues to revisit sites. By induction on t, every ordinary segment of t steps starting at v must end inside Rₜ(v).

For an ordinary position i between consecutive marks a and b its possible sites lie in

    Dᵢ = Rᵢ₋ₐ(vₐ) ∩ Rᵦ₋ᵢ(vᵦ).

The second set follows by tracing back from the other end. For a prefix site i before the first mark, use just the backward set from H7. If two different positions have **the same singleton** as their D sets, their sites must coincide. This contradicts self-avoidance without solving any disjoint-path problem.

Here are the domains used by the most common short witnesses. The program computes D for all 36 ordinary positions.

| Position | Necessary domain |
| --- | --- |
| P6 | R₁(v₇) |
| P12 | R₂(v₁₀) ∩ R₄(v₁₆) |
| P14 | R₄(v₁₀) ∩ R₂(v₁₆) |
| P29 | R₂(v₂₇) ∩ R₃(v₃₂) |
| P35 | R₂(v₃₃) ∩ R₁(v₃₆) |
| P96 | R₆(v₉₀) ∩ R₁(v₉₇) |

The [coordinate log](records/forced.txt) contains one line per assignment, then a summary. Each line starts with *layout, assignment, first P index, second P index, x, y*. These six numbers give the conflict. The next 128 integers are 64 pairs of coordinates in increasing sequence order for the H and Q marks. Indices and layout numbers start at one. Sites use the orientation and offset of [cores.txt](records/cores.txt), with bit x in row y and both starting at zero.

To verify the collisions alone, run `python3 -I check_pairs.py` from this directory. [That script](check_pairs.py) uses ordinary sets of integer pairs. It checks the H masks and contact threshold, the distinctness, colors and adjacent marked bonds, and both singleton domains at the reported site. It needs no native tools. This certificate verifies the rejection of each listed assignment. Enumerating the assignments and covering all H sets are separate required steps.

## A 49-contact example with just one overlap

In [the example with 99 distinct sites](https://github.com/0thomas/left-to-solve-biology/blob/1c281da01e6be12f40f95b3b5982e4136c943cc9/notes/hp-2d-square-benchmark-100mers/0thomas-5.md), the recorded orientation puts H7 at (7,5), H10 at (7,8) and H16 at (7,4). The only neighbor of H7 outside K is (8,5). Thus P6 must use it. Looking two steps backward from H16, the possible P14 sites are (8,3), (8,5) and (9,4). Their Manhattan distances from H10 are six, four and six, respectively. P14 has only four steps from H10. It must use (8,5) as well.

This gives a short reason why no change to the ordinary P routes repairs that example while keeping the 64 marks in place. [The example checker](near_misses.py) matches those marks and the marks of a [second example with six repeated sites](https://github.com/0thomas/left-to-solve-biology/blob/1a2aacdb2b721698fe8477e4d8bb567e0abd9df0/notes/hp-2d-square-benchmark-100mers/0thomas-3.md) to the coordinates in the record. Both examples are invalid folds. In the second one the recorded pair is P12 and P96.

## How few positions suffice for this test?

A single list of P indices covers the recorded assignments if, for every assignment, two indices in the list have the same singleton domain. The coordinate checker computes the smallest such list. It also identifies examples with **exactly** the following pairs of equal singleton domains, after testing all 36 positions.

| Example | All available pairs |
| --- | --- |
| A | (6, 14) |
| B | (14, 96) |
| C | (29, 35) or (30, 34) |
| D | (12, 96), (13, 95) or (14, 94) |

A and B require 6, 14 and 96. C needs two more positions. Regardless of which pair is chosen for C, D needs at least one further position. Thus **at least six indices** are necessary for this particular test. This argument concerns singleton domains computed from the fixed marks. It places no lower bound on the size of other kinds of proofs.

To check the minimum across all examples, start with no indices. Choose any assignment whose pairs are still uncovered. Every successful extension must include a pair from it, so branch over all its pairs and add their two indices. Every branch increases the list size. Once a list is at least as large as the best covering list known, it cannot improve the minimum. The code starts with the valid list of all ordinary positions.

## Independent enumeration of assignments

`python3 -I forced.py < records/cores.txt` uses only the standard library. It checks the supplied H sets. Their completeness depends on the earlier enumeration.

The normal [end search](endcheck.py) chooses Q locations and pairs their flanks in advance, then assigns H and solves ordinary paths. [This checker](forced.py) instead starts with the 64 labeled positions simultaneously. Each H may use any H site of its color. Each Q may use any vacancy touching two or more H, on its own color. Sites that lack the required number of neighboring H, potential Q or vacancies are removed. Every H must be taken. If the number of possible Q on a color equals demand, all those sites must also be taken.

The domains only shrink. Each fixed site is removed from all other domains. If one position is the only remaining owner of two required sites, that is impossible. If it is the only owner of one, it must use that site. A set of marked positions, grouped here by color and role, must have at least that many distinct available sites. Between successive marks, propagate the exact number of ordinary steps through sites outside the compulsory and fixed marks, then take one final adjacent step. For three successive marks with no intervening ordinary positions, the middle one needs two distinct neighbors. These are all necessary conditions. At a fixed point, branch over every site of a smallest nonsingleton domain. A complete assignment also needs an unmarked neighbor of H7.

The integer masks have a stride of 64 and a margin of 13. The input is checked to fit in 21 columns by 20 rows. Each Q is inside the H box. The longest ordinary gap has 11 ordinary positions and one last edge. Thus no expansion reaches a row boundary in the integer representation. Negative integer complements occur only when intersecting with finite masks.

`python3 compare.py < records/cores.txt` also checks the published 48-contact control, and requires the two enumerations to have no duplicate assignments and to produce exactly the same sets of 64-tuples on every supplied layout. Assignment order can differ between the two logs. The full routing check and this local obstruction are separate checks on the same fixed H sets.
