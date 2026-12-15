# Proof index

[中文证明目录](README_ZH.md) · [English overview](../README.md) · [Chinese report](../README_ZH.md) · [Verification scope](../FORMAL.md) · [Revision notes](../REVISIONS.md)

The proof chapters below are written in Chinese and work over the complex numbers. Spin-orbital chapters count individual spin orbitals; spin-adapted chapters count spatial orbitals. In all CC counts, normalization fixes the reference coefficient to one.

## Four-electron singles and doubles (CCSD)

| Manuscript (ZH) | Main question | Evidence |
|---|---|---|
| [Retained coordinates, seven orbitals, and general cubics](CCSD_GEOMETRY.md) | Which graph counts dense solutions? How many cubics are needed? | [Cubic spaces](../results/ccsd_cubics.json) |
| [Eight-orbital graph multidegrees](CCSD_48.md) | How do the affine intersections extend over infinity? | [Intersection table](../results/ccsd48.csv) |
| [Minimal generator degrees for levels {1,2,4}](LEVELS_124.md) | Which degrees contain the 46 and 120 generators? | [Quartic blocks](../results/levels124.json) |
| [Degree-34 minimal generator](CCSD_DEGREE34.md) | Why do the 63 cubics fail to define the full CCSD ideal? | [Determinant witnesses](../results/degree34.json) |
| [Normality and singularities](CCSD_NORMALITY.md) | Where do the two branches meet? | [Exact local matrices](../results/ccsd_branches.json) |
| [Unproved zero-block candidates](BLOCK_48.md) | Which boundary contributions still need proof? | [Candidates only](../results/block48.json) |

## Spin-adapted models

| Manuscript (ZH) | Topic | Evidence |
|---|---|---|
| [Spin-adapted singles (RCCS)](SPIN_ADAPTED.md) | Squared Grassmannian, sorting order, and exact sums | [RCCS table](../results/rccs.csv) |
| [Residues and asymptotics](RCCS_RESIDUES.md) | Integer bases and two leading asymptotic terms | [Closed forms](../results/rccs_closed_forms.json) |
| [Spin-adapted doubles (RCCD)](RCCD.md) | Spin projection, singularities, and physical counts | [RCCD, five orbitals](../results/rccd5_resultant.json) |
| [Non-normal local model](RCCD_LOCAL.md) | Integral extension and failure of S₂ | [Slice identities](../results/rccd_local.json) |
| [Top-dimensional zero fiber](RCCD_FIBER.md) | Support and Segre corrections | [Bounds](../results/rccd_tail.json) |
| [Four-spatial-orbital RCCSD](RCCSD_24.md) | The energy pencil and 620 simple roots | [Resultant](../results/rccsd_resultant.json) |

## Spin-orbital doubles (CCD) and growth

| Manuscript (ZH) | Topic | Evidence |
|---|---|---|
| [Six-electron CCD and adjacent complete intersections](CCD_GEOMETRY.md) | Pfaffian expansion, quadratic relations, and the first cubic truncation | [Quadrics](../results/ccd_quadrics.json) |
| [Four-electron CCD beyond complete intersection](CCD_LARGE.md) | The two largest components and the first degree loss | [All Jordan types](../results/large_ccd.json) |
| [Leading exponents](ASYMPTOTICS.md) | Upper and lower bounds from weighted parametrizations and tensor orbits | Written argument |

For the eight-orbital count, read the graph lemma in the first chapter before the five blowups. For the spin-adapted count, start with the two parameter families in the singles chapter. The [literature audit](../LITERATURE.md) distinguishes published data, existing repository proofs, and the calculations supplied here.
