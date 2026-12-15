# Reproducing the computations

The repository includes the manuscript, exact results, source code, locked Lean dependencies and four small provenance files. Run commands from the repository root. A fresh copy is useful for comparing regenerated results with the saved files.

## Python

The reference run used Python 3.10.0, SymPy 1.14.0, mpmath 1.3.0 and python-flint 0.9.0. Use an environment with a matching wheel for python-flint. Keep Python assertions enabled.

```bash
python -m pip install -r requirements.txt
python -B reproduce.py check
python -B -m unittest discover -s tests -v
```

The default check is read-only. It re-evaluates the 881-point localization formula, checks the saved polynomials for squarefreeness and common factors, compares the 50 RCCS rows against the symbolic residue coefficients, and inspects the saved Lean inventory and log. It also checks the hashes of the four source files. The regression suite recomputes the low-degree ideal and Jordan cases and exercises failure paths of the audit checker.

For a full regeneration of the numerical and symbolic artifacts, use

```bash
python -B reproduce.py python --jobs 3
```

This overwrites derived results and run logs. The process starts from the checked-in source table and uses the supplied Lean audit files for the final consistency check. It does not require a network connection once dependencies are installed. The slow parts are the six-pair symbolic residues and the exact energy-resultant interpolations. The worker count applies only to those interpolations. The Python stage does not rerun Lean.

## Lean

The project pins [Lean 4.19.0](lean/lean-toolchain) and the [mathlib revision](lean/lake-manifest.json). With elan and Git available, the first build can fetch the pinned dependencies and the mathlib cache. For a fresh checkout, run

```bash
cd lean
lake exe cache get
cd ..
python -B reproduce.py lean
```

The driver checks the generated theorem statements without overwriting them, runs `lake --wfail build`, queries [the imported environment](lean/Inventory.lean), and runs all commands in [Audit.lean](lean/Audit.lean). The explicit audit list stays unchanged. A missing or stale theorem, a missing local module, a project axiom or a forbidden theorem dependency fails the audit. The driver checks dependencies for auxiliary theorems as well. See [FORMAL.md](FORMAL.md) for the precise boundary of the proofs.

`python -B reproduce.py all --jobs 3` runs the Python and Lean stages followed by the quick comparison. Expect local changes to build transcripts and timing logs. For comparisons across platforms, compare JSON values and CSV rows independently of operating-system line endings.

## Standalone entry points

| Task | Script | Main output |
|---|---|---|
| Eight-orbital dense CCSD | [ccsd48.py](scripts/ccsd48.py) | [Graph arrays](results/ccsd48.json) |
| Generators of levels {1,2,4} through degree four | [levels124.py](scripts/levels124.py) | [Frequency blocks](results/levels124.json) |
| Four-electron CCD strata | [large_ccd.py](scripts/large_ccd.py) | [Types and bounds](results/large_ccd.json) |
| Degree-34 determinant | [degree34.py](scripts/degree34.py) | [Witnesses](results/degree34.json) |
| Closed-shell singles | [rccs.py](scripts/rccs.py) | [Data table](results/rccs.csv) |
| Energy pencil for 620 | [rccsd_fock.py](scripts/rccsd_fock.py) then [resultant620.py](scripts/resultant620.py) | [Coefficients](results/rccsd_resultant.json) |
| Energy pencils for 20 and 998 | [rccd_exact.py](scripts/rccd_exact.py) | [Four orbitals](results/rccd4_pencil.json), [five orbitals](results/rccd5_resultant.json) |

The [GitHub workflow](.github/workflows/checks.yml) runs the quick Python comparison and regression tests on pushes and pull requests. It does not rebuild mathlib, rerun the full interpolations or certify the written geometric arguments.

## 中文使用说明

先执行第一节的安装及两条检查命令。完整重算会更新派生数据及日志，建议在独立副本中进行。Lean 的新环境先在 lean 子目录取得依赖缓存，再返回仓库根运行审计。快速核验仅读取已保存的 Lean 日志，重新构建须用 lean 或 all 模式。四份随附输入可离线复核，完整论文与网页缓存只保留来源和哈希。
