# Proof index · 证明目录

[English overview](../README.md) · [中文报告](../README_ZH.md) · [Verification scope](../FORMAL.md) · [Revision notes](../REVISIONS.md)

The manuscripts use complex coefficients. The spin-orbital chapters count individual spin orbitals. The spin-adapted chapters count spatial orbitals. In all CC counts, normalization fixes the reference coefficient to one.

## 四电子 CCSD · Four-electron singles and doubles

| 文稿 | Main question | Evidence |
|---|---|---|
| [保留坐标、七轨道与一般三次式](CCSD_GEOMETRY.md) | Which graph counts dense solutions? How many cubics are needed? | [Cubic spaces](../results/ccsd_cubics.json) |
| [八轨道图多次数](CCSD_48.md) | How do the affine intersections extend over infinity? | [Intersection table](../results/ccsd48.csv) |
| [缺级模型的生成元次数](LEVELS_124.md) | Which degrees contain the 46 and 120 generators? | [Quartic blocks](../results/levels124.json) |
| [34 次极小生成元](CCSD_DEGREE34.md) | Why do the 63 cubics fail to define the full CCSD ideal? | [Determinant witnesses](../results/degree34.json) |
| [正规性与奇点](CCSD_NORMALITY.md) | Where do the two branches meet? | [Exact local matrices](../results/ccsd_branches.json) |
| [待证的零块表达式](BLOCK_48.md) | Which boundary contributions still need proof? | [Candidates only](../results/block48.json) |

## 自旋适配 · Spin-adapted models

| 文稿 | Topic | Evidence |
|---|---|---|
| [自旋适配单激发](SPIN_ADAPTED.md) | Squared Grassmannian, sorting and exact sums | [RCCS table](../results/rccs.csv) |
| [留数与渐近式](RCCS_RESIDUES.md) | Integer bases and two leading asymptotic terms | [Closed forms](../results/rccs_closed_forms.json) |
| [纯双激发](RCCD.md) | Spin projection, singularities and physical counts | [RCCD, five orbitals](../results/rccd5_resultant.json) |
| [非正规局部模型](RCCD_LOCAL.md) | Integral extension and failure of S₂ | [Slice identities](../results/rccd_local.json) |
| [最高维零纤维](RCCD_FIBER.md) | Support and Segre corrections | [Bounds](../results/rccd_tail.json) |
| [四空间轨道 RCCSD](RCCSD_24.md) | The energy pencil and 620 simple roots | [Resultant](../results/rccsd_resultant.json) |

## 自旋轨道 CCD 及增长率 · Doubles and growth

| 文稿 | Topic | Evidence |
|---|---|---|
| [六电子与相邻完全交例](CCD_GEOMETRY.md) | Pfaffian expansion, quadratic relations and the first cubic truncation | [Quadrics](../results/ccd_quadrics.json) |
| [四电子大轨道](CCD_LARGE.md) | The two largest components and the first degree loss | [All Jordan types](../results/large_ccd.json) |
| [主指数](ASYMPTOTICS.md) | Upper and lower bounds from weighted parametrizations and tensor orbits | Written argument |

For the eight-orbital count, read the graph lemma in the first chapter before the five blowups. For the spin-adapted count, start with the two parameter families in the singles chapter. The [literature audit](../LITERATURE.md) distinguishes published data, existing repository proofs and the calculations supplied here.
