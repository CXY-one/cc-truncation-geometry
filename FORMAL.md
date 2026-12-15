# 形式化范围与证据索引

## Lean 4 已验证范围

独立工程位于 [lean](lean/)。[工具链](lean/lean-toolchain) 为 Lean 4.19.0，mathlib 锁在 [lake-manifest.json](lean/lake-manifest.json) 中的 c44e0c8e。构建入口 [CCGeo.lean](lean/CCGeo.lean) 导入全部九个本地模块。使用 mathlib 的已编译依赖副本，不向同级研究仓库写入。最终执行了 **`lake --wfail build`** 和独立的 **`#print axioms`** 审计，退出码均为 0。共 86 条命名定理，构建零警告，零占位证明，零非标准公理。其中 43 条声明不依赖任何公理，其余只涉及 propext、Classical.choice、Quot.sound 的子集。[构建和逐条输出](results/lean-build.txt) · [公理 JSON](results/lean-axioms.json) · [全部审计指令](lean/Audit.lean)

| 模块 | 定理数 | 内核实际核查内容 |
|---|---:|---|
| [Identities](lean/CCGeo/Identities.lean) | 19 | 交换环里清分母后的 CCSD 三四级展开、三次方程合成、边界收缩、六阶 Pfaffian 展开、双平面极化、极大子式的线性关系、Plücker 与 Veronese 排序、嵌套配对权差，及给定三次计数式大于余维 |
| [Counting](lean/CCGeo/Counting.lean) | 13 | 二次图等比求和、六电子二次式维数的算术合并、非完全交所需严格不等式、七轨道的 43 和 1195、部分秩分层维数算术、单态修正项 |
| [Spin](lean/CCGeo/Spin.lean) | 16 | 单态局部切片的系数恒等式、混合与反对称方向的消去、两对电子生成函数的判别式、通分后的偏分式和对角式、辅助二次变量及 620、998、681 的最后算术 |
| [Fixed](lean/CCGeo/Fixed.lean) | 2 | 从行权 0,1,2,3、列权 0,4,8,12 和参考权 −19 构造 881 个不动点，验证每个分母非零并整除共同倍数 |
| [Loc0](lean/CCGeo/Loc0.lean)、[Loc1](lean/CCGeo/Loc1.lean)、[Loc2](lean/CCGeo/Loc2.lean)、[Loc3](lean/CCGeo/Loc3.lean) | 33 | 对给定定位公式，内核分别求出 $`t_0,\ldots,t_{16}`$ 和 $`g_1,\ldots,g_{16}`$ 的整数倍。Segre 逆级数保留到六次，足够覆盖公式中的余维 10、14 和最高次 16 |
| [Sums](lean/CCGeo/Sums.lean) | 3 | 调用上述定理，验证 $`2t_{16}=442066`$ 及规定平台长度下两个总和为 16966113、8897162。正式等式两侧同乘一个已知正整数 |

这三条算术定理均不依赖公理。特别地，`degree48` 的左侧是 `2 * total 16 false`。$`g_{17}=2t_{16}`$ 的几何等式及平台延长的适用范围见 [八轨道证明 §5](docs/CCSD_48.md)，Lean 使用该结论规定的倍数。`ccd6_schur` 只合并给定的 Schur 维数项。`dualBounds` 中的秩值、`pencil620` 和 `pencil998` 中的边界扣减也都是算术输入。Python 生成器在 `--check` 模式下比较预期数值、等式语句和证明调用，Lean 中的点列表、切权、Segre 系数和求和由内核实际计算。未使用 native_decide 或 Lean.ofReduceBool。Lean 定理名里的计数只指相应算术表达式。**没有在 Lean 中从 Grassmannian、射影闭包定义或物理 Schrödinger 方程推导这张交数表。**

## 书面证明范围

| 文稿 | 需要按书面数学审阅的要点 |
|---|---|
| [CCSD 基础与七轨道](docs/CCSD_GEOMETRY.md) | 保留坐标变换、图上的商丛、对称参数满射、真理想的饱和、复形簇专化、正规性与奇点分层、最高权稳定性 |
| [八轨道交数](docs/CCSD_48.md) | 三次系统五次吹起的中心、法丛及初等变换，四次余式在例外因子上的非恒零性，第 17 项的秩零、秩一与秩二边界分析 |
| [正规性](docs/CCSD_NORMALITY.md) 与 [34 次方程](docs/CCSD_DEGREE34.md) | 两个解析芽是否穷尽所有极限、方案交与深度、行列式来自群作用、对角截面的稠密性和不可约性 |
| [单激发](docs/SPIN_ADAPTED.md) 与 [留数](docs/RCCS_RESIDUES.md) | 标准单项式、Schubert 类、物理参数生成切空间、矩行列式、留数消元及固定电子对数的渐近式 |
| [单态双激发](docs/RCCD.md)、[局部模型](docs/RCCD_LOCAL.md)、[零纤维](docs/RCCD_FIBER.md) | 理想与算符的识别、特殊纤维、约化与整依赖、高度一局部化、支撑维数、Segre 修正及结式的无穷远消失阶 |
| [物理 RCCSD](docs/RCCSD_24.md) | 六二次式结式的行列式表示，能量铅笔的基底、无穷远根、参考为零的解、见证推广至一般参数 |
| [六电子 CCD](docs/CCD_GEOMETRY.md)、[四电子非完全交区](docs/CCD_LARGE.md)、[主指数](docs/ASYMPTOTICS.md) | Schur 分解、零纤维分层、历史八维基线、Jordan 型退化、表示论与张量轨道下界 |

几何结论均属第一轮研究稿，未作独立同行评审。重算交数不自动验证选定的解消或丛类。复核优先级最高的是八轨道的边界分支穷尽、$`S_2`$ 失败的局部模型和大轨道自伴矩阵分层。

## Python 精确证书和有限例子

**用于书面论证的有限证书。** 使用特征零的整数、有理数或显式代数数。秩的下界由非零子式给出，上界依靠解析的秩限制或完整核向量代入。生成器使用确定性选点寻找见证，不能从随机零值断定恒等式。大整数线性代数由 SymPy 和 python-flint 执行，结论不依赖把有限域结果当作复数结论。

- [CCSD 二次及三次块](scripts/ccsd_cubics.py) 的 42 和 257 个非空权空间，经书面最高权归约后覆盖任意虚标签数。21 个最高权关系完整展开共 11,255,688 个乘积项。[六电子二次块](scripts/ccd_quadrics.py) 则有 33 个正级块、5 类核和 113,436 个展开项。一般性依赖相应的表示论归约。
- [CCSD 两分支](scripts/ccsd_branches.py) 检验具体代数数点的两个极限、非零行列式和 8 阶子式。[34 次行列式](scripts/degree34.py) 给出非零见证，有限代入只作一致性检查，消失性的全称证明用群作用。
- [20 与 998](scripts/rccd_exact.py) 及 [620](scripts/resultant620.py) 保存消元多项式。算符构造、插值、互素性和简单根见证在 Python 中核验。Lean 仅覆盖其中部分恒等式及最后计数。
- [八维基线](scripts/baseline8.py) 核对 94 个幂零代表的矩阵秩、276 种 Cartan 模式与临界切界。幂零分类完备性及商结构来自文献。[大轨道脚本](scripts/large_ccd.py) 核对五维 27 型、六维 58 型、七个例外矩阵族、全部 64 个分层界及一处光滑见证。定义式和轨道论证另见正文。

- [缺级模型整数消元](scripts/levels124.py) 独立计算 $`d=4,n=8`$ 的一至四次极小生成元数。69 个坐标上的 219 个四次频数代表给出总核 3,248、旧关系秩 3,128。自由变量的恢复与权空间归约见 [书面证明](docs/LEVELS_124.md)。这项和 Jordan 分组的更正均为 Python 特征零证书，未额外增加 Lean 定理。

**限于所列参数的检查。** [完整二次 Gröbner 基](results/gb_summary.json) 共 9 组、30,066 条，首项检查和坐标展开只覆盖所列参数。一般项序由直化证明。[RCCS 表](results/rccs.csv) 共 50 行，其中 26 行另做不动点定位。符号留数只把 $`a=1,\dots,6`$ 的全部系数写入文件。$`a>6`$ 用一般公式，不声称逐例展开。三组 Python 定位权和一组 Lean 定位权均用来检查同一八轨道表达式。

**未证部分。** [零块草稿](docs/BLOCK_48.md) 的 16,524,334 和 16,524,048 只通过了表达式求值，未证明与相应模型的实际根数相等。六空间轨道物理 RCCD 仍无精确整数，前作的区间证书及完整曲线交数本轮未重跑。探索文件与依赖缓存不随仓库发布。

## 构建复验

[审计脚本](scripts/check_lean.py) 将 [Audit.lean](lean/Audit.lean) 当作只读的显式清单。它先构建工程，再执行 [Inventory.lean](lean/Inventory.lean)。该入口从 Lean 环境按模块归属遍历导入的常量，核对根模块和九个子模块是否全部导入，并检查每个 theorem 声明的 `collectAxioms` 结果。声明归属依据模块记录，不依赖代码缩进、属性或命名空间拼写。

本版 [完整清单](results/lean-inventory.json) 含 162 个定理声明。有源码位置的 86 个名字必须和显式清单完全相等，依赖集逐一与 `#print axioms` 输出核对。其余 76 个无源码位置的辅助声明同样检查依赖白名单。此分组取决于固定工具链给出的声明范围元数据。审计检查已编译证明的公理依赖，不从定理名字推断科学意义。

根目录的第一条命令运行整套检查。其后列出可单独执行的 Lean 命令。

```powershell
python -B reproduce.py lean
Set-Location -LiteralPath .\lean
lake --wfail build
lake env lean -DwarningAsError=true Inventory.lean
lake env lean -DwarningAsError=true Audit.lean
```

[验收快照](results/verification.json) 为已有系数和摘要的快速复核。完整再生成见 [复现入口](reproduce.py)。本版日志来自没有本项目 .olean 的隔离副本，重新编译根模块和九个子模块。第三方依赖复用了已编译的 mathlib 缓存。重复运行 Lake 时，增量日志可更短。
