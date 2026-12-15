# 文献版本、已有结论与查重边界

**检索日为新加坡时间 2026-12-15。** 只检索到该日可访问内容。以下定理号、页码按列出的 arXiv 版本。四篇均回读实际 PDF 和版本历史，关键公式、表格另查版面。检索索引有时仍显示 FGNP 首版摘要。MathRepo、GitHub 及作者的 Zenodo 附件分别查阅。检索没有覆盖尚未公开的稿件、所有未索引代码或本月后半月，不能据此认证全球优先权。

## 一、四篇主文献

### 1. Faulstich、Sturmfels、Sverrisdóttir（FSS）

[Algebraic Varieties in Quantum Chemistry](https://arxiv.org/abs/2308.05258v2)，v1 为 2023-08-09，v2 为 2024-04-03。[Foundations of Computational Mathematics 25(4), 1167–1198 (2025)](https://doi.org/10.1007/s10208-024-09657-8)，2024 在线。正文中 $`d`$ 是电子数、$`n`$ 是自旋轨道数。$`|I\setminus[d]|`$ 为相对参考的级别。命题 2.4 给指数参数的多项式逆；定理 2.5 用均匀块置换给带符号的坐标和。§3 令 $`\sigma`$ 外振幅为零，取归一化指数像的射影闭包。定理 3.2 给关于参考坐标饱和的齐次素理想，仿射参考图为完全交。定理 3.5 给单激发 Plücker Grassmannian，命题 3.7 给粒子空穴对偶，定理 3.10 给级别加法封闭的线性判据，超出可达级别的情况先用对偶。

[§5，式 (26)–(27)](https://arxiv.org/pdf/2308.05258v2#page=16) 要求参考系数非零，投影列含参考及所选级，两个投影列成比例。一般矩阵下的复解计数为 CC degree。定理 5.2 给孤立根界 $`(\dim V+1)\deg V`$，推论 5.3 给线性情形；其后期望非线性时严格小于该界，本轮图引理给直接论证。命题 5.8 处理超曲面。定理 5.11 的联立与投影等价条件为 $`\sigma=\{a,2a,\ldots,ka\}`$。所以 $`\{1,2,4\}`$ 的表格问题只按投影方程解读。首版猜想 5.5 在 v2 已为**定理**，由 BSS 解决。

[例 3.8，p.11](https://arxiv.org/pdf/2308.05258v2#page=11) 的 $`(d,n)=(3,7)`$ 经对偶给四电子七轨道 CCSD，维数 30、七个三次生成元、次数 43、CC degree 1195。该页规定 mingens 从一次开始计数。[例 3.9，p.12](https://arxiv.org/pdf/2308.05258v2#page=12) 的两个问号均在 CC degree 行，§6 说明表格使用数值同伦和可行的符号核查。

| 四电子八轨道 | 维数 | 射影次数 | v2 表中 mingens 原印 | 本文核验的极小生成元 |
|---|---:|---:|---|---|
| CCSD | 52 | 442,066 | [0,0,63] | 前三次 [0,0,63]，另有 [34 次极小类](docs/CCSD_DEGREE34.md) |
| 缺级投影模型 | 53 | 221,033 | [0,46,120] | **一至四次 [0,0,46,120]** |

缺级列少了一个前导零。令 $`V`$ 为 CCSD、$`W`$ 为保留 $`\{1,2,4\}`$ 的簇。$`V\subset W`$ 推出 $`I(W)_2\subset I(V)_2=0`$，且 $`\dim I(W)_3\le63`$。因而 46 和 120 不可能分别属于二次和三次。独立的 [整数分块消元](scripts/levels124.py) 给出三次 46 和极小四次 120，细节见 [缺级模型证明](docs/LEVELS_124.md)。两列均不由已列低次数据断言更高次数为零。

### 2. Borovik、Sturmfels、Sverrisdóttir（BSS）

[Coupled Cluster Degree of the Grassmannian](https://arxiv.org/abs/2310.15474v2)，v1 为 2023-10-24，v2 为 2024-04-08。[Journal of Symbolic Computation 128, 102396 (2025)](https://doi.org/10.1016/j.jsc.2024.102396)。定理 1 把 Plücker 情形 CC degree 化为大胞腔参数化图的总次数（各多次数直接相加，亦即双锥的单射影化次数）。不是带二项权的 Segre 嵌入次数。引理 5 给双线性比例条件。定理 2 得 $`\mathrm{CCdeg}(\mathrm{Gr}(2,n))=\frac{2}{n}\binom{2n-2}{n-1}-1`$。引理 7 给 $`d=2`$ 图的无平方首项二次 Gröbner 基，命题 10 和推论 11 讨论 GT 退化与体积。注 6 讨论对称约束、非退化和实解问题，本轮按逐点求值满射处理复一般对称矩阵的简单性，不声称全实。

[猜想 14，pp.11–12](https://arxiv.org/pdf/2310.15474v2#page=11) 固定 §4 坐标及项序。三个子句分别是 FFLV Khovanskii 基提升到图、图理想和相应环面理想各有无平方首项 Gröbner 基、CFFLV 归一化体积等于 CC degree。注 15 给 $`(3,6),(3,7),(3,8),(3,9),(4,8)`$ 的计算核查，$`(3,10),(4,9)`$ 处当时只算环面次数。注意论文未要求两个初理想相等。后来的体积结果与指定交错序的第二句需分开。本轮 RCCS 的平方 Veronese **像理想**另有项序，不能拿来替代 BSS 的图理想猜想。

### 3. Faulstich、Sverrisdóttir（FS）

[Algebraic Geometry for Spin-Adapted Coupled Cluster Theory](https://arxiv.org/abs/2601.16646v3)，v1 为 2026-01-23，v2 为 01-29，v3 为 02-05。[式 (9)](https://arxiv.org/pdf/2601.16646v3#page=5) 采用单电子积分和自旋求和的二电子积分。$`d=2k,\ n=2m`$。定理 3.6 给单态维数 $`N(m+1,k+1)`$，定理 4.4 给不变激发环，式 (57) 为三阶广义永久式。命题 4.6 给不变指数的仿射可逆性，式 (61) 后按正级取子空间及射影闭包。定理 4.8 已经证明单激发为 $`\nu_2(\mathrm{Gr}(k,m))`$，维数 $`k(m-k)`$、次数 $`2^{k(m-k)}\deg\mathrm{Gr}(k,m)`$。命题 4.9 给一般上界，定理 4.10 给一对电子的 $`2^m-1`$。没有把一般 $`k`$ 的 CC degree 或四电子 RCCD 正规性列作有编号猜想；§4.2 说明 CCD、CCSD 射影次数通式缺失。式 (65) 后谈的是一般 $`h,v`$。投影说明只写所选级，但式 (66)、(67) 的行数和能量归一化均需参考行，本项目按后一致的方系统。

[表 1，p.23](https://arxiv.org/pdf/2601.16646v3#page=23) 已报四电子 $`m=4,5`$ 的 RCCD 数值 20、998；[§5.2.1，p.24](https://arxiv.org/pdf/2601.16646v3#page=24) 已报 $`m=4`$ 的 RCCSD 数值 620。它们不应写成首次数值发现。表中 GCCD 在 $`n=8`$ 写 72，而 FSS 例 3.9、FGNP 例 4.1 的一般矩阵为 73。物理选择定则确会降低根数，表格并未给出逐列参数同一性的证明，故不能强行合并。表中 $`n=11`$ 的 $`3.2\times10^{11}`$ 数量级也与 FGNP v2 猜想公式约 $`3.195\times10^{12}`$ 不同。式 (68) 图下标印作 $`\{1,2\}`$，但 §5.3 全段讨论 RCCD。§5.3 和 §5.4 两次一般计算的 11,920,113 与 11,920,154 相差 41；作者亦认为可能都有遗漏，不能由相差 41 推出任何一方漏根的确数。

### 4. Faulstich、Galgano、Neuhaus、Portakal（FGNP）

[On the Coupled Cluster Doubles Truncation Variety of Four Electrons](https://arxiv.org/abs/2602.16580v2)。[v1，2026-02-18](https://arxiv.org/pdf/2602.16580v1) 摘要曾称结合理论和数值可得 $`n\le12`$ 的完全交。[v2，2026-11-19](https://arxiv.org/pdf/2602.16580v2) 调整为 $`n\ge13`$ 的否定证明及较小规模的证据。**本项目采用 v2 的强度。**

定义 1.4、命题 2.1、式 (2.2)–(2.3) 给出 $`d=4`$ 纯双激发的仿射图。置 $`D=6\binom{n-4}2,\ s=\binom{n-4}4`$，虚空间为 $`W`$，按占据互补配对可写 $`\mathcal Q=\sum_{i=1}^3 A_i\wedge B_i`$。奇级置零，仿射上 $`\psi_4=\mathcal Q`$。$`V_P`$ 是无穷远二次零纤维的锥，$`V_Q`$ 为朴素齐次化，真簇由 $`u\psi_4-\mathcal Q`$ 按 $`u`$ 饱和。命题 2.4、推论 2.6 把指定二次式的完全交与 $`V_Q`$ 相等及次数 $`2^s`$ 联系起来。例 2.2 讨论 8、9，明确说明 10 的一次直接理想计算两周未结束；不能把表中的 10 当通用 Gröbner 基证明。命题 2.7 利用线性子空间排除 $`n\ge13`$ 的指定完全交。定理 3.4 给 Pfaffian 张量积的线性张成描述；§3 的断开双激发专门情形才有单个纯张量分解。

| v2 的明确猜想 | 准确范围 | 查重结果 |
|---|---|---|
|[2.8，p.10](https://arxiv.org/pdf/2602.16580v2#page=10)|指定 $`P_J`$ 为完全交恰当 $`n\le12`$，等价于朴素闭包正确|下节 CXY-one 公开稿已给补充证明|
|[4.2，p.18](https://arxiv.org/pdf/2602.16580v2#page=18)|$`D`$ 变量的 $`s`$ 个一般二次式图总次数，$`s<D`$ 时 $`(D-s+2)2^s-1`$，否则 $`2^{D+1}-1`$|已有切片证明，可用预期基底余维取代一般性|
|[4.3，p.19](https://arxiv.org/pdf/2602.16580v2#page=19)|四电子 $`n\le12`$ 一般矩阵 CCD degree 为 $`(D-s+2)2^s-1`$|公开稿已给整条区间的论证，未覆盖 $`n\ge13`$ 的精确全值|

例 4.1 的 $`n=9`$ 行确实印为 $`2^5=36`$ 和 1,925，且 p.19 的 bound 栏又印 1,935。正确射影次数是 32，$`(60+1)\times32=1,952`$，一般 CC degree 是 1,823。$`n=11,12`$ 的相应公式值为 3,195,455,668,223 和 118,059,162,071,741,130,342,399。式 (4.1) 的文字只提二级，实际计数须含参考行，同上。

## 二、关联文献与后续引证

- [Sverrisdóttir–Faulstich，JCTC 20 (2024)，8517–8528](https://doi.org/10.1021/acs.jctc.4c00644)；[开放全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11465470/)，[预印本 pp.16–17](https://arxiv.org/pdf/2405.12238#page=16)。这里明确写出 442066 来自数值切片，CCSD 的 16,952,996 在仅完成两轮且还在发现新解时停止。文中 CCD 的认证说法不能挪到 CCSD。与本轮 16,966,113 的算术差为 13,117，不用该差分析具体追踪失败原因。
- [Sverrisdóttir, Algebraic Varieties in Second Quantization](https://doi.org/10.1137/25M1762956)，SIAM J. Appl. Algebra Geom. 10(2), 490–517 (2026)。[v2 定理 6.1](https://arxiv.org/pdf/2505.17276v2#page=22) 有“保留级没有长度大于一的偶分拆”的假设。CCD 等单等级可用，CCSD 则必须分清原振幅图和保留态坐标图。§7 的 1195 也涉及粒子空穴处理。
- [Price、Stelzer、Sverrisdóttir, Plane Partitions and Spin Adapted Quantum States，v2](https://arxiv.org/abs/2601.06295v2)，2026-11-17。定理 1.2 为 Narayana 总维数，命题 2.11、2.12 和 §4 给 Cauchy 分解、永久式 Gröbner 基与不变激发模型。后续用到 $`R_2,R_4`$ 的判别以此版为准。
- [Feigin，Birational Maps to Grassmannians, Representations and Poset Polytopes](https://doi.org/10.1007/s10468-024-10273-x)，[arXiv 版](https://arxiv.org/abs/2403.10074)。[Feigin–Makhlin，Truncated Grassmannians: polytopes, representations, and Cauchy formulas](https://arxiv.org/abs/2610.40891v1)，2026-10-29，§3 推论 3.3、3.4 及 §5 定理 5.9。图 Hilbert 函数、FFLV 多面体和支配截断的 Cauchy 公式为先行结果。本轮将其最高次齐次部作矩积分，得到 RCCS 的单变量阶乘行列式。
- [Shibuta, Toric ideals for high Veronese subrings of toric algebras](https://doi.org/10.1215/ijm/1369841790)，p.904，讨论平方自由初理想向 Veronese 逆像的传递。[Constantinescu, Veronese Algebras and Modules of Rings with Straightening Laws](https://arxiv.org/abs/1201.2851)，定理 3.1、3.3，分别给出离散直化代数与 Hibi 环的二次 Veronese 情形。RCCS 文稿重在当前线性极小坐标的显式项序与约化基，未据此宣称首次得到一般存在性。
- [Kempf–Laksov 行列式](https://people.math.osu.edu/anderson.2804/ecag/bookECAG.2021.8.31.pdf#page=150)、[Rosenthal–Zelevinsky 的 Schubert 点重数](https://arxiv.org/abs/math/9901057)、[Bruns–Vetter 定理 4.3](https://www.home.uni-osnabrueck.de/wbruns/brunsw/detrings.pdf)、[Edidin–Graham 定位定理 2、3](https://arxiv.org/abs/alg-geom/9508001)、[Huh 定理 21](https://arxiv.org/abs/1008.4749) 为交数与直化背景。[复形簇定理 4.1](https://sites.lsa.umich.edu/hochster/wp-content/uploads/sites/1337/2024/10/hjps_2023_06_07.pdf#page=8) 用于七轨道特纤维；使用该综述的准确理想版本，避开早期 Hodge 代数描述的勘误。[D'Andrea–Dickenstein](https://arxiv.org/abs/math/0007036) 给 Bézout 型结式背景，本文对用到的六二次式行列式另给证明。
- 另查 [2512.20414](https://arxiv.org/abs/2512.20414)，其问题为锥形交叉和分岔，未见相同固定参考图的多次数定理。

## 三、MathRepo、Zenodo、GitHub

[MathRepo A–Z](https://mathrepo.mis.mpg.de/AZ.html) 及 [CC degree of the Grassmannian 专页](https://mathrepo.mis.mpg.de/CCdegreeGrassmannian/) 回读了 verifyTheorem14functions.m2、verify39.m2，后者检验 Hilbert 级数和两个首项理想的根性，专页还列 9real_sols.jl。网页的 Theorem 14 标识与 arXiv v2 的 Conjecture 14 不一致；以正文为准。未在那里找到一般 CCSD、RCCD 正规性或六电子 CCD 次数的解答。

[FGNP 的 Zenodo 17912500](https://doi.org/10.5281/zenodo.17912500) 四附件均下载阅读。Verify saturation 默认 $`n=8`$。两个 Julia 程序抽取同伦迭代器的一个成功有限非奇异点作 Jacobian 数值秩；CC degree.m2 默认在 $`\mathbb F_{31991}`$ 上 $`D=3,s=2`$ 抽样一般二次图。它们未提供 $`n=12`$ 的全分支上界证明。

直接 GitHub API 查询仓库、README 和默认分支提交。下面是已公开研究代码和文稿，均与本机同名方向的既有项目重合，故不作为本轮首次成果。提交固定到检索返回的快照，未将 GitHub 公开等同于同行评审。

- [four-electron-ccd-conjectures，afe2bb4](https://github.com/CXY-one/four-electron-ccd-conjectures/tree/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d)，2026-12-01。给 FGNP 2.8、4.2、4.3 书面论证和有限 Lean 证书，含 $`n\le12`$ 正规、$`n=12`$ 零纤维可约但射影簇正规的论证。**$`n\ge13`$ 的一般正规性、Cohen–Macaulay 性及精确次数未由该仓库解决。**
- [bss-conjecture-14，b4ad1da](https://github.com/CXY-one/bss-conjecture-14/tree/b4ad1daceb33793070130e011251f7fba95269b2)，2026-12-01。区分提升、体积、替代项序存在性和指定交错 grevlex 的一般未决问题。
- [spin-adapted-cc-geometry，3305182](https://github.com/CXY-one/spin-adapted-cc-geometry/tree/3305182635cab78dcf88cdf93b11da70a743d663)，2026-12-02。已有一般 RCCS 的两种图积分和逐不动点定位和、RCCD 完全交分界、20 与 998 证明、六空间轨道射影次数 722024、稠密 13280615、块 12558592 及物理界。该版明确留下非完全交范围的正规性和 CM 性。本轮不把其已得结果重复列为新发现。
- [Tangle Solve CHEM-000235](https://github.com/tangle-solve/problem-e4fbe0ca-4a78-475d-8519-17279467b208) 收录一般 CCSD 计数任务，标记为 unverified。该页面只能作问题线索。

## 四、检索记录与仍可推进的问题

arXiv 网站精确短语 [truncation varieties](https://arxiv.org/search/?query=%22truncation+varieties%22&searchtype=all&source=header) 和单数形式各返回上述 FSS、FS、FGNP 和 second quantization 四项。[coupled cluster degree](https://arxiv.org/search/?query=%22coupled+cluster+degree%22&searchtype=all&source=header) 返回 BSS 和 second quantization。继续以 CC degree、spin-adapted coupled cluster、coupled cluster 与 Grassmannian 或 algebraic geometry 的组合、作者名、文号、442066、221033、16952996 等检索。另查 GitHub 搜索 Truncation variety/CCD、coupled cluster/Grassmannian、各篇文号及站点定向检索。查询 URL 和本地响应见 [查询清单](sources/extra_queries.json)、[补充来源](sources/extra_sources.json)、[索引](results/source_manifest.json)。API 的 total_count 与实际返回条数个别不符，以实际回读条目为限。

[INSPIRE 的 FS 引证查询](https://inspirehep.net/api/literature?q=refersto:recid:3110859) 返回 FGNP，[FGNP 引证](https://inspirehep.net/api/literature?q=refersto:recid:3121435) 为空。OpenAlex 单篇元数据报 FGNP 6、FS 4 条引用，但引用列表及 Semantic Scholar 引证请求返回 429。此项不完整；不能用 INSPIRE 零命中断定无人跟进。四篇书目信息还查 Crossref 与版本历史。

在实际读到的来源中，没有找到四电子八轨道两处问号的精确图多次数、单态非完全交范围的正规性判别、一般 $`q`$ 四电子 CCSD 极小三次空间公式、六电子二次空间分类或本轮两对电子物理 RCCS 闭式的同命题证明。此为查重结论，不是未发表声明。进一步优先题是四电子八轨道物理二体 CCSD 的精确整数、六空间轨道物理 RCCD 的完整边界重数、非完全交 RCCD 的全局归一化、四电子更多轨道 CCSD 的完整极小生成表与全局奇点维数，以及六电子首次三次 CCD 的完整射影次数。

### 补查

MathRepo 全站可下载的 searchindex.js 中另有 [SagbiHomotopy 项目](https://mathrepo.mis.mpg.de/SagbiHomotopy/)。回读其 CCEquations.zip 内三份 Julia 源码及 [2506.06264 表 3](https://arxiv.org/abs/2506.06264)，内容是 Grassmannian 上单激发方程算法，非本轮 CCSD 问号。Tangle 仓库的根目录 API 只返回 README，全部 PR 查询返回空列表。[OpenCitations 的 FGNP 记录](https://opencitations.net/index/api/v2/citations/doi:10.48550/arxiv.2602.16580) 及 [FS 记录](https://opencitations.net/index/api/v2/citations/doi:10.48550/arxiv.2601.16646) 均返回空数组。OpenAlex 引证过滤页和 Europe PMC 补查未得到完整列表。见 [逐项状态](sources/search_citations.json)。二次检索仍不足以断言绝对首创。

### 本轮后续结果的定位

对 FSS 例 3.9 的两个模型应分别处理。缺级模型的 46 和 120 属于三次和极小四次，见 [完整频数块](results/levels124.json)。对四电子八自旋轨道 CCSD，本文的 [34 次截面分析](docs/CCSD_DEGREE34.md) 给出更高次关系的必要性。它和例 3.9 的 63 个三次式计数相容，限制的是把该列解读为完整极小生成表的做法。对四电子非完全交区间，[零纤维分析](docs/CCD_LARGE.md) 的八维基础调用 [Antonyan–Oeding v3](https://arxiv.org/abs/2205.09741v3) 的分次表示论和表 10，并采用 [前作对 94 行代表的转录](https://github.com/CXY-one/four-electron-ccd-conjectures/blob/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d/n12/nilpotent/nilpotent_normal_forms.json)。本轮重新构造配对与轨道导数矩阵，未把上述分类和转录作为本轮新成果。
