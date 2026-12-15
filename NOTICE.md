# Sources, attribution and scope

The literature record is in [LITERATURE.md](LITERATURE.md). The manuscripts distinguish previously reported counts from new derivations and computational checks. This repository contains working research material developed with AI assistance. A separate AI-assisted review led to the [listed revisions](REVISIONS.md). No claim of global priority or journal review is made.

## Previous manuscripts and code

- [Four-electron CCD, commit afe2bb4](https://github.com/CXY-one/four-electron-ccd-conjectures/tree/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d) supplies the eight-virtual-orbital dimension argument and a transcription of exterior-basis representatives. The computational recheck is in [baseline8.py](scripts/baseline8.py).
- [BSS Conjecture 14, commit b4ad1da](https://github.com/CXY-one/bss-conjecture-14/tree/b4ad1daceb33793070130e011251f7fba95269b2) distinguishes the proposed monomial order from other orders with squarefree leading terms.
- [Spin-adapted CC geometry, commit 3305182](https://github.com/CXY-one/spin-adapted-cc-geometry/tree/3305182635cab78dcf88cdf93b11da70a743d663) supplies the earlier RCCS graph integrals, the four-electron RCCD complete-intersection threshold, earlier proofs of the counts 20 and 998, and the six-spatial-orbital results attributed to that project.
- The [levels {1,2,4} generator check](scripts/levels124.py) adapts the independent frequency-block calculation in Appendix B of the supplied GPT-6 review. It includes exact kernel substitutions and saves all 219 representative quartic blocks.

## Included inputs

[antonyan94.json](sources/antonyan94.json) is the numerical transcription of Table 10 of [Antonyan, translated and supplemented by Oeding, arXiv:2205.09741v3](https://arxiv.org/abs/2205.09741v3), obtained from [the upstream snapshot](https://github.com/CXY-one/four-electron-ccd-conjectures/blob/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d/n12/nilpotent/nilpotent_normal_forms.json). The orbit classification is a mathematical input. The repositories' own computations do not establish completeness of that classification.

The other three files under [sources](sources/) record public search URLs and response statuses. The [SHA-256 manifest](results/source_manifest.json) describes the larger local research cache at the time of the original search. Papers, third-party source archives, raw API responses, build caches and the internal review report are excluded from the publication snapshot.

No new license has been assigned to this manuscript and code collection. Third-party works remain subject to their original terms. Lean, mathlib and Python packages are obtained separately.
