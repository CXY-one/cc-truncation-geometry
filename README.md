# Algebraic geometry of coupled-cluster truncation varieties

[中文研究报告](README_ZH.md) · [Proof index](docs/README.md) · [Reproduction](REPRODUCIBILITY.md) · [Lean scope](FORMAL.md) · [Literature](LITERATURE.md) · [Revisions](REVISIONS.md)

This repository studies polynomial coupled-cluster equations over the complex numbers. The main calculation concerns four electrons in eight spin orbitals. For a generic complex symmetric Hamiltonian, the written argument gives **16,966,113 normalized CCSD solutions**. The projective degree of the same variety is **442,066**.

The two counts use different intersections. The projective degree counts points in a general linear slice. The CC degree counts solutions on the fixed-reference chart, with the reference equation included. For the dense matrix family the latter is the sum of the graph multidegrees. The count for a physical two-body CCSD Hamiltonian at this size remains open.

## Results at a glance

| Four electrons | Dimension | Projective degree | Generic dense CC degree | Proof |
|---|---:|---:|---:|---|
| Seven spin orbitals, CCSD | 30 | 43 | 1,195 | [Ideal and singularities](docs/CCSD_GEOMETRY.md) |
| Eight spin orbitals, CCSD | 52 | 442,066 | **16,966,113** | [Graph multidegrees](docs/CCSD_48.md) |
| Eight spin orbitals, levels {1,2,4} | 53 | 221,033 | **8,897,162** | [Projected equations](docs/CCSD_48.md) |

[Faulstich, Sturmfels and Sverrisdóttir, Example 3.9](https://arxiv.org/pdf/2308.05258v2#page=12) lists both eight-orbital projective degrees and leaves the CC counts blank. The [2024 numerical study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11465470/) reported an incomplete monodromy count of about 16,952,996. The proof uses a resolution of the graph, including a separate analysis of the seventeenth multidegree. The [intersection table](results/ccsd48.csv) and [full sequences](results/ccsd48.json) record the arithmetic.

**Low-degree correction.** For the model with levels {1,2,4}, the numbers of minimal homogeneous generators in degrees 1 through 4 are **[0, 0, 46, 120]**. The printed list in Example 3.9 shifts the last two counts down by one degree. [An integer calculation](docs/LEVELS_124.md) accounts for all 219 representative quartic blocks. No assertion is made about higher degrees of that model.

**The CCSD ideal.** The eight-orbital ideal has 63 minimal cubics. A [degree-34 determinant](docs/CCSD_DEGREE34.md) gives a necessary higher generator and a reduced linear section with components of degrees 2 and 32. The [local analysis](docs/CCSD_NORMALITY.md) gives projective singular locus dimension 50 and proves failure of normality and Serre's S₂ condition for four-electron CCSD from eight spin orbitals onward.

## Spin adaptation and doubles

The spin-adapted model uses the SU(2)-invariant excitation ring of [Faulstich and Sverrisdóttir](https://arxiv.org/abs/2601.16646v3). Here the orbital counts are **spatial**. The physical family uses complexified symmetric one-electron integrals and eightfold-symmetric two-electron integrals.

| Electron pairs | Spatial orbitals | Model | Projective degree | Dense CC | Physical CC |
|---:|---:|---|---:|---:|---:|
| 2 | 4 | RCCS | 32 | 61 | 41 |
| 2 | 5 | RCCS | 320 | 621 | 231 |
| 3 | 6 | RCCS | 21,504 | 41,983 | 3,483 |
| 2 | 4 | RCCD | 2 | 21 | 20 |
| 2 | 5 | RCCD | 64 | 1,087 | 998 |
| 2 | 4 | RCCSD | 62 | 681 | 620 |

- [RCCS](docs/SPIN_ADAPTED.md) gives an explicit sorting order in minimal coordinates, Schubert sums and a factorial determinant. [Physical asymptotics](docs/RCCS_RESIDUES.md) and [50 exact examples](results/rccs.csv) distinguish the two Hamiltonian families.
- [RCCD geometry](docs/RCCD.md) and the [RCCSD pencil](docs/RCCSD_24.md) give characteristic-zero checks of the previously reported physical counts 20, 998 and 620. The exact six-spatial-orbital physical RCCD count remains open.
- [Spin-orbital CCD](docs/CCD_GEOMETRY.md) treats six-electron quadratic relations. The [four-electron analysis beyond the complete-intersection range](docs/CCD_LARGE.md) now includes all 58 six-dimensional Jordan types. The first correction for thirteen spin orbitals remains 124,320.

## Reproduce the checks

Use a Python 3.10 environment and run these commands from the repository root.

```bash
python -m pip install -r requirements.txt
python -B reproduce.py check
python -B -m unittest discover -s tests -v
```

The quick check uses saved coefficients. The regression suite also recomputes the two corrected cases. To rebuild the Lean project and compare its actual environment against the read-only audit list, run `python -B reproduce.py lean` with Lean 4.19.0 and the locked mathlib dependencies. See [setup and full recomputation](REPRODUCIBILITY.md).

## Evidence and limitations

This is a research manuscript with AI-assisted drafting and review. The proofs are in Chinese. The [Lean log](results/lean-build.txt) records 86 explicitly named theorems and the [environment inventory](results/lean-inventory.json) includes 76 additional auxiliary theorems. The kernel checks the specified identities and finite arithmetic. The geometric arguments, including the blowup centers and boundary exclusions, are written proofs. The [two zero-block candidates](docs/BLOCK_48.md) remain unproved.

The project makes no claim of global priority or formal peer review. See [sources and attribution](NOTICE.md) for earlier work, data provenance and redistribution scope.

## Contact

* **Email**: `CAOXIANYUE2020@gmail.com`
