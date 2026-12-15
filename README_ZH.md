# 耦合簇截断簇的代数几何

[English](README.md) · [证明目录](docs/README_ZH.md) · [文献查重](LITERATURE.md) · [复现说明](REPRODUCIBILITY.md) · [形式化范围](FORMAL.md) · [修订记录](REVISIONS.md)

我们研究耦合簇（CC）截断簇的定义方程和奇点，利用这些几何结构计算复根数，并研究根数随轨道数增加的增长规律。

## 核心贡献

- **[两个精确 CC degree](docs/CCSD_48.md)** · 四电子八自旋轨道下，CCSD 有 **16,966,113** 个解，缺级模型 {1,2,4} 的投影方程有 **8,897,162** 个解。这给出了 [FSS 例 3.9](https://arxiv.org/pdf/2308.05258v2#page=12) 留空的两个一般稠密计数。
- **[34 次极小生成元](docs/CCSD_DEGREE34.md)** · 四电子八自旋轨道的 CCSD 理想除了 63 个三次式，还需要 34 次方程。对任意虚轨道数 $`q\ge4`$，一个 Schur 模的维数给出这类生成元的个数下界。
- **[正规性与奇点](docs/CCSD_NORMALITY.md)** · 四电子 CCSD 从 **8 个自旋轨道**起不正规且不满足 Serre 条件 $`S_2`$。[RCCD](docs/RCCD_LOCAL.md) 的相应分界是 **6 个空间轨道**。
- **[自旋适配的物理根数](docs/RCCS_RESIDUES.md)** · 给出一至六对电子的 RCCS 闭式，以及任意固定电子对数的递推。两对及以上的双项渐近公式揭示了物理与稠密根数的增长率差异。
- **[次数的渐近增长](docs/ASYMPTOTICS.md)** · 固定电子数时，CCD 与 CCSD 的射影次数和一般稠密 CC degree 具有相同的对数主项。我们分别确定了自旋轨道模型和闭壳层模型的主指数。

## 研究成果总览

CCD 只保留双激发，CCSD 同时保留单、双激发。前缀 **R** 表示闭壳层自旋适配模型。

**射影次数**是一般线性截面的点数。**CC degree** 是把参考系数归一化为 1、保留参考行后得到的孤立复根数。**稠密族**取一般复对称矩阵。自旋适配模型的**物理族**取一般复化的对称单电子积分和八重对称二电子积分。仅有单谱不足以保证参数的一般性，具体分子上的根数可能不同。

| 研究方向 | 结论与适用范围 | 状态 |
|---|---|---|
| [八轨道精确计数](docs/CCSD_48.md) | 两个稠密根数、完整图多次数和无穷远修正 | `Theorem` |
| [物理 RCCSD](docs/RCCSD_24.md) | 对已报告数值 **620** 给出特征零证明，所有解均为单根且能量互异 | `Exact certificate` |
| [物理 RCCD](docs/RCCD.md) | 用独立整数消元复得四、五空间轨道的已知根数 **20** 和 **998** | `Independent proof` |
| [CCSD 定义理想](docs/CCSD_DEGREE34.md) | [三次生成元精确公式](docs/CCSD_GEOMETRY.md)、34 次行列式、两分支次数为 **2 和 32** 的约化截面 | `Theorem` |
| [缺级模型 {1,2,4}](docs/LEVELS_124.md) | 次数 1–4 的极小生成元数为 **[0, 0, 46, 120]** | `Correction` |
| [CCSD](docs/CCSD_NORMALITY.md) 与 [RCCD](docs/RCCD_LOCAL.md) | 四电子的正规性、$`S_2`$ 与 Cohen–Macaulay 性精确分界 | `Theorem` |
| [RCCS](docs/SPIN_ADAPTED.md) | 显式 Gröbner 基、Schubert 求和、阶乘行列式和[物理根数渐近式](docs/RCCS_RESIDUES.md) | `Theorem` |
| [四电子零纤维](docs/RCCD_FIBER.md) | RCCD 从七空间轨道起有唯一顶维分支，[CCD](docs/CCD_LARGE.md) 从十三自旋轨道起有两个 | `Theorem` |
| [六电子 CCD](docs/CCD_GEOMETRY.md) | 全部二次关系和完全交分界 | `Theorem` |
| [固定电子数的增长率](docs/ASYMPTOTICS.md) | 张量轨道次数下界及与上界一致的主指数 | `Theorem` |
| [四电子六空间轨道 RCCD](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/RELEASE_NOTES.md) | 射影次数 **722,024**，稠密 CC degree **13,280,615** | `Previous work` |
| 物理根数 | 四电子[八自旋轨道 CCSD](docs/BLOCK_48.md) 与[六空间轨道 RCCD](docs/RCCD.md) | `Open problem` |

`Theorem` 表示本项目的书面定理，`Exact certificate` 表示附有一般性证明的特征零计算证书，`Independent proof` 表示对已有证明的结论给出独立推导。文献更正、前作成果与开放问题分别标为 `Correction`、`Previous work` 和 `Open problem`。详见[文献查重及检索范围](LITERATURE.md)。

## 01 · 精确枚举与交叉理论

考虑从保留态坐标到截断簇 $`V`$ 上完整态的映射，取它的图闭包。令 $`D=\dim V`$，记 $`g_i`$ 为用源空间的 $`D-i`$ 个一般超平面和靶空间的 $`i`$ 个一般超平面切图得到的交数。[图计数引理](docs/CCSD_GEOMETRY.md)分别给出两种次数。

```math
\deg V=g_D,\qquad \mathrm{CCdeg}_{\mathrm{dense}}(V)=\sum_{i=0}^{D}g_i .
```

| 自旋轨道模型 | 电子数 | 自旋轨道数 | 维数 | 射影次数 | 稠密 CC degree |
|---|---:|---:|---:|---:|---:|
| [CCSD](docs/CCSD_GEOMETRY.md) | 4 | 7 | 30 | 43 | 1,195 |
| [CCSD](docs/CCSD_48.md) | 4 | 8 | 52 | 442,066 | **16,966,113** |
| [缺级投影 {1,2,4}](docs/CCSD_48.md) | 4 | 8 | 53 | 221,033 | **8,897,162** |
| [CCD](docs/CCD_GEOMETRY.md) | 5 | 10 | 100 | 33,554,432 | 2,583,691,263 |

**八自旋轨道。** [Faulstich、Sturmfels 与 Sverrisdóttir（FSS）](https://arxiv.org/pdf/2308.05258v2#page=12) 已列出两个射影次数。对缺级模型 {1,2,4}，这里的根数仅适用于该文的投影方程。[2024 年的单值群追踪](https://pmc.ncbi.nlm.nih.gov/articles/PMC11465470/) 在停止时已找到约 16,952,996 个 CCSD 解，当时仍在发现新解。

CCSD 的计算用到五次吹起。前三次吹起后，在 **881 个环面不动点**上精确计算局部化公式，再单独分析边界，证明 $`g_{17}=442{,}066`$。[前 17 项](results/ccsd48.csv)之和为 1,051,737，[后 36 项](results/ccsd48.json)均为 442,066。计入边界修正后，根数比上界 $`53\deg V`$ 少 **6,463,385**。

**为什么 620 是精确值。** 对两对电子、四个空间轨道的 RCCSD，[Faulstich 与 Sverrisdóttir](https://arxiv.org/pdf/2601.16646v3#page=24) 已报告数值 620。[能量矩阵束证明](docs/RCCSD_24.md)从 638 次结式中剔除九个二重辅助因子，验证[剩余的 620 次多项式](results/rccsd_resultant.json)无重根，再用第二次消元排除参考系数为零的点。

## 02 · 定义理想与奇点结构

### 为什么必须有 34 次方程

对四电子 CCSD，记虚自旋轨道数为 $`q=n-4`$，$`j`$ 次极小齐次生成元数为 $`\beta_j`$。簇的维数为 $`4q+6\binom q2`$。当 $`q=4`$ 时，令参考及全部单激发坐标同时为零。在这个线性空间上，所有低于 34 次的关系都恒为零。一个 [17 × 17 二次式矩阵的行列式](docs/CCSD_DEGREE34.md)恰好切出方案交。该交是**约化超曲面**，两个不可约分支的次数分别为 2 和 32。

当 $`q\ge4`$ 时，34 次极小生成元空间包含一个矩形分拆对应的 Schur 模。其维数给出下界。

```math
\beta_{34}\ \ge\ \dim S_{(17,17,17,17)}\mathbb C^q
=\prod_{i=1}^{4}\prod_{j=5}^{q}\frac{17+j-i}{j-i}.
```

当 $`q=4,5,6`$ 时，[上述下界](results/generator_bounds.json)分别是 **1**、**5,985** 和 **8,756,055**。所有 $`q\ge0`$ 均无二次关系，[三次极小生成元的个数](docs/CCSD_GEOMETRY.md)有精确公式。

```math
\begin{aligned}
\beta_3={}&7\binom q3+35\binom q4+74\binom q5+86\binom q6\\
&+59\binom q7+23\binom q8+4\binom q9 .
\end{aligned}
```

**FSS 例 3.9 的次数更正。** 缺级模型 {1,2,4} 的原表把两个次数都标低了一次。[219 个四次分块](results/levels124.json)确认 46 个生成元位于三次，120 个位于四次。去掉自由的四级坐标后，四次关系空间维数为 3,248，其中一次式乘三次关系张成的子空间维数为 3,128。两者之差给出 **120 个极小四次式**。更高次的完整生成表仍未知。

### 四电子分类

这里 $`n`$ 表示自旋轨道数，$`m`$ 表示空间轨道数。下表讨论各自线性张成空间中的射影闭包。

| 模型 | 范围 | 完全交 | 正规 | Serre 条件 $`S_2`$ | Cohen–Macaulay |
|---|---|:---:|:---:|:---:|:---:|
| [CCSD](docs/CCSD_GEOMETRY.md) | $`4\le n\le6`$ | 是 | 是 | 是 | 是 |
| [CCSD](docs/CCSD_GEOMETRY.md) | $`n=7`$ | 否 | 是 | 是 | 是 |
| [CCSD](docs/CCSD_NORMALITY.md) | $`n\ge8`$ | 否 | 否 | 否 | 否 |
| [RCCD](docs/RCCD.md) | $`2\le m\le5`$ | 是 | 是 | 是 | 是 |
| [RCCD](docs/RCCD_LOCAL.md) | $`m\ge6`$ | 否 | 否 | 否 | 否 |

七自旋轨道的 CCSD 奇点集有维数为 **24 和 23** 的分支。八自旋轨道的奇点集维数恰为 **50**。对每个 $`q\ge4`$，[局部模型](docs/CCSD_NORMALITY.md)都给出两个光滑分支，其交在分支内的余维为 $`2+4(q-4)`$。

RCCD 的完全交分界来自[前作](NOTICE.md)。五空间轨道时，奇点集有[三个 14 维分支](docs/RCCD.md)。从六空间轨道起，[局部证明](docs/RCCD_LOCAL.md)构造了一个严格的有限双有理扩张，它在余维一处与原环一致。由此可见射影簇本身已不满足 $`S_2`$。

## 03 · 自旋适配耦合簇理论

记 $`k`$ 为电子对数，$`m`$ 为空间轨道数。[Faulstich 与 Sverrisdóttir](https://arxiv.org/pdf/2601.16646v3#page=18) 已将单激发截断簇（RCCS）识别为 $`\nu_2(\mathrm{Gr}(k,m))`$，并给出单对电子的物理根数。这里沿用其 SU(2) 不变激发环和[前作的图积分](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/docs/CCS.md)。

我们在极小线性坐标中构造了[显式约化二次 Gröbner 基](docs/SPIN_ADAPTED.md)，首单项式均无平方因子。[九套实例](results/gb_summary.json)共含 30,066 个二次式。Schubert 求和给出稠密族和物理族的两种根数。稠密族的全部图多次数还可以用阶数为 $`a=\min(k,m-k)`$ 的阶乘行列式独立求得。

| 模型 | $`(k,m)`$ | 维数 | 射影次数 | 稠密 CC | 物理 CC |
|---|---|---:|---:|---:|---:|
| RCCS | (2,4) | 4 | 32 | 61 | 41 |
| RCCS | (2,5) | 6 | 320 | 621 | 231 |
| RCCS | (2,6) | 8 | 3,584 | 6,997 | 1,245 |
| RCCS | (3,6) | 9 | 21,504 | 41,983 | 3,483 |
| RCCD | (2,4) | 10 | 2 | 21 | [20](results/rccd4_pencil.json) |
| RCCD | (2,5) | 21 | 64 | 1,087 | [998](results/rccd5_resultant.json) |
| RCCSD | (2,4) | 14 | 62 | 681 | [620](results/rccsd_resultant.json) |

### 物理 RCCS 的闭式、递推与双项渐近

记 $`P_a(m)`$ 为一般物理参数下的 RCCS 复根数。单对电子时 $`P_1(m)=2^m-1`$。两对电子且 $`m\ge4`$ 时，[对角线提取](docs/SPIN_ADAPTED.md)给出闭式

```math
P_2(m)=4^m-2m\,3^{m-1}+(m-4)2^{m-1}+1 .
```

对任意固定 $`a\ge1`$，[留数公式](docs/RCCS_RESIDUES.md)表明当 $`m`$ 充分大时，$`P_a(m)`$ 可写成有限项之和，每项是关于 $`m`$ 的多项式乘以一个整数的 $`m`$ 次幂。因此它最终满足常系数线性递推。固定 $`a\ge2`$，令 $`b_a=3\cdot2^{a-2}`$。当 $`m\to\infty`$ 时，

```math
P_a(m)=2^{am}
-\frac{2m^{2a-3}\,b_a^m}{3\cdot12^{a-2}(a-1)!(a-2)!}
+O_a\!\left(m^{2a-4}b_a^m\right).
```

对 $`a\ge2`$，物理根数与稠密根数的 $`m`$ 次方根分别趋于 $`2^a`$ 和 $`(2a)^a`$。详见[一至六对电子的闭式系数](results/rccs_closed_forms.json)和 [50 组精确算例](results/rccs.csv)。

### RCCD 的零纤维

对四电子和 $`q=m-2\ge5`$ 个虚空间轨道，[二次映射的仿射零纤维](docs/RCCD_FIBER.md)有唯一的最高维不可约分支，一般重数为一。记 $`e=\binom{q+1}{2}`$，该分支维数为 $`e+2q`$，射影化后的次数为 $`2e\binom{2q-2}{q-1}`$。其余分支上的点均由至多四维的虚子空间支持。这一分类决定了图多次数首次偏离 $`g_i=2^i`$ 的位置和修正量。七空间轨道时，[首个修正项](results/rccd_tail.json)为 $`g_{31}=2^{31}-2{,}100`$。

## 04 · 一般结构与渐近增长

### 自旋轨道纯双激发

对六电子，令 $`q=n-6`$。[二次关系空间](docs/CCD_GEOMETRY.md)的维数为 $`15\binom q4+q\binom q5+35\binom q6+15\binom q8`$。完全交性在 11 个轨道时已经失效，三阶项 $`T_2^3/6`$ 到 12 个轨道才首次出现。

| 自旋轨道数 | 完全交 | 几何结构与二次关系 |
|---|:---:|---|
| 6–9 | 是 | 线性簇 |
| 10 | 是 | 余维 15，由 15 个二次式定义 |
| 11 | 否 | 余维 75，有 80 个独立二次式 |
| 12 及以上 | 否 | 12 轨道时维数 225，[余维 226，有 296 个独立二次式](results/ccd_quadrics.json) |

对**四电子**，[FGNP](https://arxiv.org/abs/2602.16580v2) 已证明从十三自旋轨道起，CCD 不再是完全交。我们以[八虚轨道的前作结果](https://github.com/CXY-one/four-electron-ccd-conjectures/tree/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d)为基础，分类了非完全交区间的零纤维顶维分支。

当 $`q=n-4\ge9`$ 时，令 $`N=\binom q2`$。[CCD 零纤维](docs/CCD_LARGE.md)恰有两个顶维分支，来自两族极大全迷向三维子空间。每个分支的仿射维数均为 $`3N+3`$，一般重数为一，射影次数为 $`4(N^3-N)/3`$。两者共同给出 $`g_{3N-2}=2^{3N-2}-8(N^3-N)/3`$。十三自旋轨道时，首个修正从 $`2^{106}`$ 中扣除 **124,320**。这给出了图多次数的首个修正，全和仍未知。

### CCD 和 CCSD 的共同增长规律

固定电子数，令虚轨道数 $`q`$ 增长。记 $`M`$ 为射影次数或一般稠密 CC degree，$`D`$ 为簇的维数。[主指数定理](docs/ASYMPTOTICS.md)给出

```math
\log M=s\binom q2\log r+O_{r,s}\!\big(q\log(q+2)\big),
\qquad M^{1/D}\longrightarrow r .
```

| 模型 | 虚轨道数 $`q`$ | $`r`$ | $`s`$ |
|---|---|---:|---:|
| 自旋轨道，$`d\ge4`$ 个电子 | $`n-d`$ | $`\lfloor d/2\rfloor`$ | $`\binom d2`$ |
| 闭壳层单态，$`k\ge2`$ 对电子 | $`m-k`$ | $`k`$ | $`k^2`$ |

加入单激发不改变主指数。证明按每对虚轨道的指标之和分组，从中提取相互独立的张量轨道。

**张量轨道次数下界。** 设核心张量沿 $`r`$ 个输入因子展开所得的各个行 Gram 矩阵都是单位阵的正数倍。取 $`p\ge s`$，用彼此独立的 $`p\times s`$ 矩阵作用在这些因子上，所得像的射影闭包 $`Z_p`$ 满足

```math
\deg Z_p\ge
\frac{(rs(p-s))!}{s^{rs(p-s)}}
\left(\prod_{j=0}^{s-1}\frac{j!}{(p-s+j)!}\right)^r .
```

将这些下界相乘，得到与加权 Bézout 上界相同的主指数。稠密族的根数下界不能直接推广到物理二体参数族。

## 未解决的问题

- 四电子八自旋轨道 CCSD 与四电子六空间轨道 RCCD 的物理根数均未知。[两种受限零块 CCSD 计算](docs/BLOCK_48.md)尚未得到证明，也不能给出物理族的上下界。
- 四电子八自旋轨道 CCSD 与缺级模型 {1,2,4} 的完整极小生成表仍未知。超过八个自旋轨道时，CCSD 的全局奇点集也有待刻画。
- [六电子十二自旋轨道 CCD](results/ccd_bounds.json) 和[四电子十三个及以上自旋轨道 CCD](results/large_ccd.json) 已知部分图多次数，完整射影次数和 CC degree 仍待求解。

## 验证与修订

[修订记录](REVISIONS.md)涵盖生成元次数更正、五维 27 型与六维 58 型 Jordan 枚举以及六项回归测试。[Lean 审计日志](results/lean-build.txt)和[环境清单](results/lean-inventory.json)记录了 86 条具名定理与 76 条辅助声明的公理依赖核查。Lean 核验指定恒等式和有限算术。吹起中心、边界排除等几何论证仍以书面证明为准。

使用 Python 3.10，在仓库根目录运行快速复核。

```bash
python -m pip install -r requirements.txt
python -B reproduce.py check
python -B -m unittest discover -s tests -v
```

快速复核读取已有证书，核验结果见[复验快照](results/verification.json)。[复现说明](REPRODUCIBILITY.md)列出全量再生成步骤和 Lean 4.19.0 构建命令（`python -B reproduce.py lean`）。

**研究状态。** 15 份研究文稿均为中文。研究、写作和独立复核均有 AI 辅助，尚未经正式同行评审。截至 2026-12-15 的文献查重无法确认全球优先权。详见[来源与归属](NOTICE.md)。

**联系邮箱** · [CAOXIANYUE2020@gmail.com](mailto:CAOXIANYUE2020@gmail.com)
