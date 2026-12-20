# Orbits of graded Keller maps of weight (1,−1,−2)

Archived on Zenodo: [doi:10.5281/zenodo.25459331](https://doi.org/10.5281/zenodo.25459331) (all versions).

Paper and verification scripts: *Orbits of graded Keller maps of weight (1,−1,−2): Gallagher's
family and a second family* (12 pages, `paper/graded-keller-orbits.pdf`).

Graded Keller maps are polynomial maps `F: C^3 → C^3` with constant Jacobian determinant that are
equivariant for the `G_m`-action of weight `(1,−1,−2)`; the counterexamples to the Jacobian
conjecture in dimension three (Alpöge's map, Gallagher's family) are of this kind. Equivalence is
the action of pairs of equivariant automorphisms of source and target.

- **Theorem A (Gallagher's family).** For seeds `p` in a dense open set, two members are in the
  same orbit if and only if their seeds are proportional. The orbits of geometric degree `N` are,
  at generic points, in bijection with an open subset of a projective space of dimension `N − 3`,
  and the admissible markings of a seed give distinct orbits. For `N = 5` this answers, at generic
  points and for graded equivalence, Ju's question on the orbit space of the quartic-seed class
  (Zenodo 25050487, Open problem (5)).
- **Theorem B (a second family).** For every `m ≥ 2`, maps of geometric degree `2m` built from the
  plane maps of A. Maeda (doi:10.5281/zenodo.25402961), indexed by `(g, s⋆)`; for generic `g` the
  orbits correspond to `(g, s⋆)` modulo two scalings, giving `(m − 2)`-dimensional families of
  pairwise inequivalent maps.
- **Theorem C.** The two families share no orbit.

## Status

Written proofs, not formalized, not refereed by a human expert. The text was read once by an
independent AI system and its corrections are incorporated. Developed with the assistance of Claude
(Anthropic).

## Scripts

See Section 10 of the paper. `scripts/gen.py` writes Singular scripts (`python gen.py m seed W0`);
`check_jac.py`, `cov.py`, `kq.py`, `base3.py`, `mono.py` and `scripts/gallagher/*.py` use Python
with sympy (and numpy for `mono.py`); `fibre_m2.sing` runs in Singular.

## Licence

Paper (`paper/`): CC BY 4.0 (`LICENSE-PAPER`). Scripts (`scripts/`): MIT (`LICENSE`).
