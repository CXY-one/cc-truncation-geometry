# Algebraic geometry of coupled-cluster truncation varieties

[中文研究报告](README_ZH.md) · [Proof index](docs/README.md) · [Literature](LITERATURE.md) · [Reproduction](REPRODUCIBILITY.md) · [Lean scope](FORMAL.md) · [Revisions](REVISIONS.md)

We study the defining equations and singularities of coupled-cluster (CC) truncation varieties, then use their geometry to count complex solutions as the number of orbitals grows.

## Main contributions

- **[Exact CC degrees](docs/CCSD_48.md)** · For four electrons in eight spin orbitals, we obtain **16,966,113** for CCSD and **8,897,162** for the projected levels {1,2,4}. These are the two generic dense counts left open in [FSS Example 3.9](https://arxiv.org/pdf/2308.05258v2#page=12).
- **[A degree-34 minimal generator](docs/CCSD_DEGREE34.md)** · The four-electron CCSD ideal in eight spin orbitals needs a degree-34 equation in addition to its 63 cubics. For $`q\ge4`$ virtual spin orbitals, a Schur module bounds the number of degree-34 generators from below.
- **[Normality and singularities](docs/CCSD_NORMALITY.md)** · For four electrons, CCSD loses normality and Serre’s $`S_2`$ condition at **eight spin orbitals**. [RCCD](docs/RCCD_LOCAL.md) loses both at **six spatial orbitals**.
- **[Physical spin-adapted counts](docs/RCCS_RESIDUES.md)** · For RCCS we give closed forms through six electron pairs and a recurrence for any fixed pair count. From two pairs onward, the two-term asymptotic expansion shows how fast the physical and dense counts diverge.
- **[Asymptotic growth](docs/ASYMPTOTICS.md)** · For CCD and CCSD at fixed electron number, the projective degree and generic dense CC degree obey the same leading logarithmic growth law. We determine its exponent in both spin-orbital and closed-shell models.

## Research overview

CCD retains doubles and CCSD retains singles and doubles. The prefix **R** denotes the closed-shell spin-adapted models.

A **projective degree** counts points in a general linear section. A **CC degree** counts isolated complex solutions with the reference coefficient fixed to one and the reference equation included. **Dense** means a generic complex symmetric matrix. **Physical** denotes generic complexified symmetric one-electron integrals and eightfold-symmetric two-electron integrals in the spin-adapted model. A simple spectrum alone does not ensure genericity. Counts can differ for a specific molecule.

| Topic | Result and scope | Status |
|---|---|---|
| [Eight-orbital enumeration](docs/CCSD_48.md) | Both dense counts, with all graph multidegrees and the corrections at infinity | `Theorem` |
| [Physical RCCSD](docs/RCCSD_24.md) | Characteristic-zero proof of the numerical count **620**. All roots are simple with distinct energies | `Exact certificate` |
| [Physical RCCD](docs/RCCD.md) | Independent integer elimination recovers the known counts **20** and **998** for four and five spatial orbitals | `Independent proof` |
| [CCSD equations](docs/CCSD_DEGREE34.md) | [Exact cubic count](docs/CCSD_GEOMETRY.md), degree-34 determinant and a reduced section with components of degrees **2 and 32** | `Theorem` |
| [Levels {1,2,4}](docs/LEVELS_124.md) | Minimal generator counts in degrees 1–4 are **[0, 0, 46, 120]** | `Correction` |
| [CCSD](docs/CCSD_NORMALITY.md) and [RCCD](docs/RCCD_LOCAL.md) | Sharp thresholds for normality, $`S_2`$ and the Cohen–Macaulay property for four electrons | `Theorem` |
| [RCCS](docs/SPIN_ADAPTED.md) | Explicit Gröbner basis, Schubert sums, factorial determinant and [physical asymptotics](docs/RCCS_RESIDUES.md) | `Theorem` |
| [Four-electron zero fibers](docs/RCCD_FIBER.md) | One largest component for RCCD from seven spatial orbitals, [two for CCD](docs/CCD_LARGE.md) from thirteen spin orbitals | `Theorem` |
| [Six-electron CCD](docs/CCD_GEOMETRY.md) | All quadratic relations and the complete-intersection threshold | `Theorem` |
| [Fixed-electron growth](docs/ASYMPTOTICS.md) | Tensor-orbit lower bounds and a matching leading exponent | `Theorem` |
| [Four-electron RCCD, six spatial orbitals](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/RELEASE_NOTES.md) | Projective degree **722,024** and dense CC degree **13,280,615** | `Previous work` |
| Physical counts | Four-electron [CCSD in eight spin orbitals](docs/BLOCK_48.md) and [RCCD in six spatial orbitals](docs/RCCD.md) | `Open problem` |

`Theorem` denotes a written proof here. `Exact certificate` marks a characteristic-zero computation with a proof of genericity. `Independent proof` indicates that an earlier proof exists. The [literature review](LITERATURE.md) records prior results and the limits of the search.

## 01 · Exact enumeration

Take the closure of the graph from retained state coordinates to the full state in $`V`$. For $`D=\dim V`$, let $`g_i`$ count intersections with $`D-i`$ general source hyperplanes and $`i`$ general target hyperplanes. The [graph lemma](docs/CCSD_GEOMETRY.md) gives the two counts.

```math
\deg V=g_D,\qquad \mathrm{CCdeg}_{\mathrm{dense}}(V)=\sum_{i=0}^{D}g_i .
```

| Spin-orbital model | Electrons | Spin orbitals | Dimension | Projective degree | Dense CC degree |
|---|---:|---:|---:|---:|---:|
| [CCSD](docs/CCSD_GEOMETRY.md) | 4 | 7 | 30 | 43 | 1,195 |
| [CCSD](docs/CCSD_48.md) | 4 | 8 | 52 | 442,066 | **16,966,113** |
| [Projected levels {1,2,4}](docs/CCSD_48.md) | 4 | 8 | 53 | 221,033 | **8,897,162** |
| [CCD](docs/CCD_GEOMETRY.md) | 5 | 10 | 100 | 33,554,432 | 2,583,691,263 |

**Eight spin orbitals.** [Faulstich, Sturmfels and Sverrisdóttir (FSS)](https://arxiv.org/pdf/2308.05258v2#page=12) tabulated both projective degrees. For levels {1,2,4}, our count applies only to their projected equations. The [2024 monodromy study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11465470/) stopped at about 16,952,996 CCSD solutions while still finding new ones.

The CCSD calculation uses five blowups. After the first three, we evaluate the localization formula exactly at **881 torus fixed points**. A separate boundary argument proves $`g_{17}=442{,}066`$. The [first 17 entries](results/ccsd48.csv) sum to 1,051,737. The [remaining 36 entries](results/ccsd48.json) each equal 442,066. The resulting count falls below $`53\deg V`$ by **6,463,385**.

**Why 620 is exact.** For two electron pairs in four spatial orbitals, [Faulstich and Sverrisdóttir](https://arxiv.org/pdf/2601.16646v3#page=24) reported 620 numerical RCCSD solutions. The [energy-pencil proof](docs/RCCSD_24.md) removes nine auxiliary factors of multiplicity two from a degree-638 resultant. The [degree-620 residual polynomial](results/rccsd_resultant.json) is squarefree, and a second elimination excludes points with zero reference coefficient.

## 02 · Defining ideals and singularities

### A necessary degree-34 equation

For four-electron CCSD, let $`q=n-4`$ count virtual spin orbitals. Write the number of minimal homogeneous generators of degree $`j`$ as $`\beta_j`$. The variety has dimension $`4q+6\binom q2`$. At $`q=4`$, set the reference and all singles coordinates to zero. Every relation of degree below 34 vanishes identically on this linear space. The [determinant of a 17 × 17 matrix of quadrics](docs/CCSD_DEGREE34.md) cuts out the scheme-theoretic intersection. It is a **reduced hypersurface** with irreducible components of degrees 2 and 32.

For $`q\ge4`$, the degree-34 generator space contains a rectangular Schur module. Its dimension gives a lower bound.

```math
\beta_{34}\ \ge\ \dim S_{(17,17,17,17)}\mathbb C^q
=\prod_{i=1}^{4}\prod_{j=5}^{q}\frac{17+j-i}{j-i}.
```

The [lower bounds](results/generator_bounds.json) for $`q=4,5,6`$ are **1**, **5,985** and **8,756,055**. The [cubic count](docs/CCSD_GEOMETRY.md) is exact for every $`q\ge0`$, and there are no quadratic relations.

```math
\begin{aligned}
\beta_3={}&7\binom q3+35\binom q4+74\binom q5+86\binom q6\\
&+59\binom q7+23\binom q8+4\binom q9 .
\end{aligned}
```

**Correction to FSS Example 3.9.** For levels {1,2,4}, the table shifts both counts down by one degree. Our [219 quartic blocks](results/levels124.json) confirm 46 cubics and 120 minimal quartics. Removing the free fourth-level coordinate leaves 3,248 quartic relations, of which 3,128 come from multiplying cubics by linear forms. The full list in higher degrees is open.

### Four-electron classification

Here $`n`$ counts spin orbitals and $`m`$ counts spatial orbitals. The table concerns the projective closures in their linear spans.

| Model | Range | Complete intersection | Normal | Serre $`S_2`$ | Cohen–Macaulay |
|---|---|:---:|:---:|:---:|:---:|
| [CCSD](docs/CCSD_GEOMETRY.md) | $`4\le n\le6`$ | Yes | Yes | Yes | Yes |
| [CCSD](docs/CCSD_GEOMETRY.md) | $`n=7`$ | No | Yes | Yes | Yes |
| [CCSD](docs/CCSD_NORMALITY.md) | $`n\ge8`$ | No | No | No | No |
| [RCCD](docs/RCCD.md) | $`2\le m\le5`$ | Yes | Yes | Yes | Yes |
| [RCCD](docs/RCCD_LOCAL.md) | $`m\ge6`$ | No | No | No | No |

The CCSD singular locus has components of dimensions **24 and 23** at seven spin orbitals. Its dimension is **50** at eight. For every $`q\ge4`$, the [local model](docs/CCSD_NORMALITY.md) exhibits two smooth branches meeting in codimension $`2+4(q-4)`$.

For RCCD, [earlier work](NOTICE.md) established the complete-intersection threshold. At five spatial orbitals the singular locus has [three components of dimension 14](docs/RCCD.md). From six onward the [local proof](docs/RCCD_LOCAL.md) constructs a strict finite birational extension that agrees with the original ring in codimension one. This detects the failure of $`S_2`$ on the projective variety itself.

## 03 · Spin-adapted coupled-cluster theory

Write $`k`$ for the number of electron pairs and $`m`$ for the number of spatial orbitals. [Faulstich and Sverrisdóttir](https://arxiv.org/pdf/2601.16646v3#page=18) identified the singles variety (RCCS) with $`\nu_2(\mathrm{Gr}(k,m))`$ and gave the one-pair physical count. We use their SU(2)-invariant excitation ring and [earlier graph integrals](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/docs/CCS.md).

Our [explicit reduced quadratic Gröbner basis](docs/SPIN_ADAPTED.md) has squarefree leading monomials in minimal coordinates. [Nine examples](results/gb_summary.json) contain 30,066 quadrics in total. Schubert sums evaluate both CC counts. An independent factorial determinant of size $`a=\min(k,m-k)`$ recovers all dense multidegrees.

| Model | $`(k,m)`$ | Dimension | Projective degree | Dense CC | Physical CC |
|---|---|---:|---:|---:|---:|
| RCCS | (2,4) | 4 | 32 | 61 | 41 |
| RCCS | (2,5) | 6 | 320 | 621 | 231 |
| RCCS | (2,6) | 8 | 3,584 | 6,997 | 1,245 |
| RCCS | (3,6) | 9 | 21,504 | 41,983 | 3,483 |
| RCCD | (2,4) | 10 | 2 | 21 | [20](results/rccd4_pencil.json) |
| RCCD | (2,5) | 21 | 64 | 1,087 | [998](results/rccd5_resultant.json) |
| RCCSD | (2,4) | 14 | 62 | 681 | [620](results/rccsd_resultant.json) |

### Physical RCCS counts, recurrences and asymptotics

Let $`P_a(m)`$ count generic physical RCCS roots. For one pair, $`P_1(m)=2^m-1`$. For two pairs and $`m\ge4`$, [diagonal extraction](docs/SPIN_ADAPTED.md) yields the closed form

```math
P_2(m)=4^m-2m\,3^{m-1}+(m-4)2^{m-1}+1 .
```

For every fixed $`a\ge1`$, once $`m`$ is sufficiently large, the [residue formula](docs/RCCS_RESIDUES.md) expresses $`P_a(m)`$ as a finite sum of polynomials in $`m`$ times integer bases raised to $`m`$. It therefore satisfies a constant-coefficient linear recurrence. For fixed $`a\ge2`$, put $`b_a=3\cdot2^{a-2}`$. As $`m\to\infty`$,

```math
P_a(m)=2^{am}
-\frac{2m^{2a-3}\,b_a^m}{3\cdot12^{a-2}(a-1)!(a-2)!}
+O_a\!\left(m^{2a-4}b_a^m\right).
```

For $`a\ge2`$, the $`m`$-th roots of the physical and dense counts tend to $`2^a`$ and $`(2a)^a`$, respectively. See the [closed forms through six pairs](results/rccs_closed_forms.json) and [50 exact examples](results/rccs.csv).

### The RCCD zero fiber

For four electrons and $`q=m-2\ge5`$ virtual spatial orbitals, the [affine zero fiber of the quadratic map](docs/RCCD_FIBER.md) has a unique largest irreducible component of generic multiplicity one. With $`e=\binom{q+1}{2}`$, its dimension is $`e+2q`$ and its projectivization has degree $`2e\binom{2q-2}{q-1}`$. Every point on the other components is supported on a virtual subspace of dimension at most four. This determines the first departure from $`g_i=2^i`$. At seven spatial orbitals, [the first corrected term](results/rccd_tail.json) is $`g_{31}=2^{31}-2{,}100`$.

## 04 · General structure and asymptotic growth

### Spin-orbital doubles

For six electrons set $`q=n-6`$. The [space of quadratic relations](docs/CCD_GEOMETRY.md) has dimension $`15\binom q4+q\binom q5+35\binom q6+15\binom q8`$. The complete-intersection property fails at 11 orbitals. The cubic term $`T_2^3/6`$ first appears at 12.

| Spin orbitals | Complete intersection | Geometry and quadratic relations |
|---|:---:|---|
| 6–9 | Yes | Linear variety |
| 10 | Yes | 15 quadrics in codimension 15 |
| 11 | No | Codimension 75 with 80 independent quadrics |
| 12 and above | No | At 12, dimension 225 and [codimension 226 with 296 independent quadrics](results/ccd_quadrics.json) |

For **four electrons**, [FGNP](https://arxiv.org/abs/2602.16580v2) established failure of complete intersection from thirteen spin orbitals onward. Building on the [eight-virtual-orbital case](https://github.com/CXY-one/four-electron-ccd-conjectures/tree/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d), we classify the largest components in this range.

For $`q=n-4\ge9`$, let $`N=\binom q2`$. The [CCD zero fiber](docs/CCD_LARGE.md) has exactly two top-dimensional components, from the two families of maximal isotropic three-planes. Each has affine dimension $`3N+3`$, generic multiplicity one and projective degree $`4(N^3-N)/3`$. Together they give $`g_{3N-2}=2^{3N-2}-8(N^3-N)/3`$. At thirteen spin orbitals this subtracts **124,320** from $`2^{106}`$. It determines the first correction to the graph multidegrees. The full sum is still unknown.

### A common growth law for CCD and CCSD

Fix the electron number and let $`q`$ grow. For either the projective degree or the generic dense CC degree, write $`M`$ for the quantity being counted and $`D`$ for the variety dimension. The [leading-exponent theorem](docs/ASYMPTOTICS.md) gives

```math
\log M=s\binom q2\log r+O_{r,s}\!\big(q\log(q+2)\big),
\qquad M^{1/D}\longrightarrow r .
```

| Model | Virtual orbitals $`q`$ | $`r`$ | $`s`$ |
|---|---|---:|---:|
| Spin-orbital, $`d\ge4`$ electrons | $`n-d`$ | $`\lfloor d/2\rfloor`$ | $`\binom d2`$ |
| Closed-shell singlet, $`k\ge2`$ pairs | $`m-k`$ | $`k`$ | $`k^2`$ |

Adding singles leaves the leading exponent unchanged. The proof groups virtual pairs by their index sum and extracts independent tensor orbits.

**Tensor-orbit bound.** Suppose each of the $`r`$ input flattenings of a core tensor has row Gram matrix equal to a positive multiple of the identity. For $`p\ge s`$, act on these factors by independent $`p\times s`$ matrices. The projective closure $`Z_p`$ of the image satisfies

```math
\deg Z_p\ge
\frac{(rs(p-s))!}{s^{rs(p-s)}}
\left(\prod_{j=0}^{s-1}\frac{j!}{(p-s+j)!}\right)^r .
```

Multiplying these lower bounds matches the leading exponent of the weighted Bézout upper bound. The dense lower bound does not extend automatically to physical two-body parameters.

## Open problems

- For four electrons, the physical counts remain unknown for CCSD at eight spin orbitals and RCCD at six spatial orbitals. The [two CCSD zero-block calculations](docs/BLOCK_48.md) remain unproved and give no physical bounds.
- We still lack the full minimal generating sets for four-electron CCSD and levels {1,2,4} in eight spin orbitals, and a description of the full CCSD singular locus for more than eight spin orbitals.
- The [known prefixes](results/ccd_bounds.json) for six-electron CCD at twelve spin orbitals and [four-electron CCD from thirteen onward](results/large_ccd.json) leave the final projective and CC degrees undetermined.

## Verification and revisions

The [revision record](REVISIONS.md) covers the generator correction, all 27 five-dimensional and 58 six-dimensional Jordan types, and six regression tests. The [Lean audit](results/lean-build.txt) checks 86 named theorems and [76 auxiliary declarations](results/lean-inventory.json). Lean verifies specified identities and finite arithmetic. The geometric arguments, including the blowup centers and boundary exclusions, are written proofs.

Run the quick checks from the repository root with Python 3.10.

```bash
python -m pip install -r requirements.txt
python -B reproduce.py check
python -B -m unittest discover -s tests -v
```

The quick check reads saved certificates. See the [verification snapshot](results/verification.json) and [reproduction guide](REPRODUCIBILITY.md) for full regeneration and the Lean 4.19.0 build (`python -B reproduce.py lean`).

**Research status.** The 15 manuscripts are in Chinese. AI tools assisted the research, writing and independent review. The work has not undergone formal peer review. The literature search through 2026-12-15 does not establish global priority. See [sources and attribution](NOTICE.md).

**Contact** · [CAOXIANYUE2020@gmail.com](mailto:CAOXIANYUE2020@gmail.com)
