# 自旋适配单激发的齐次理想、精确根数与渐近

[后续的指数多项式定理](RCCS_RESIDUES.md) 给出固定电子对数的物理渐近式。

本章给出矩形中分拆的有限求和、稠密计数的阶乘行列式及一般 $`m`$ 的两对电子物理闭式。它们利用 [Faulstich–Sverrisdóttir，以下简称 FS](https://arxiv.org/abs/2601.16646v3) 的状态空间和 [既有 CXY-one 文稿](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/docs/CCS.md) 中的两种图交数。这里重给两类交数的证明，后面的求值不逐个枚举解消图上的不动点。原有结果与本轮推导分界见 [文献记录](../LITERATURE.md)。

## 1. 约定与物理入口

有 $`2k`$ 个电子，$`m`$ 个**空间**轨道，$`2m`$ 个自旋轨道，双占据参考为前 $`k`$ 个空间轨道，$`q=m-k`$。复化后取 SU(2) 不变子空间，等价于取 $`\mathrm{SL}_2`$ 不变量。只固定 $`S_z=0`$ 不能代替此条件。激发算符

```math
X_{ib}=a^\dagger_{b\uparrow}a_{i\uparrow}
       +a^\dagger_{b\downarrow}a_{i\downarrow}
\quad (1\le i\le k<b\le m)
```

两两可交换。按 [FS 定理 3.6、4.4、命题 4.6](https://arxiv.org/pdf/2601.16646v3) 与 [Price–Stelzer–Sverrisdóttir 定理 1.2、命题 2.12](https://arxiv.org/pdf/2601.06295v2)，它们生成不变 Artinian 激发环 $`R`$，关系为可重复行列的三阶永久式

```math
\sum_{\tau\in S_3}X_{i_1 b_{\tau(1)}}X_{i_2 b_{\tau(2)}}X_{i_3 b_{\tau(3)}}=0 .
```

代入参考态给不变空间的线性同构，维数为 $`N=\binom{m+1}k\binom{m+1}{k+1}/(m+1)`$。激发级别就是分次，$`R_1`$ 维数 $`kq`$，$`R_2`$ 维数 $`\binom{kq+1}2`$。对选定正级之和作指数再作用于参考态，取射影 Zariski 闭包。正次数理想幂零，指数与对数互逆。环本身的三次永久式 Gröbner 基与下文**射影簇的二次 Gröbner 基**是两个不同的理想。

设 $`G=\mathrm{Gr}(k,m)`$，$`S`$ 为恒等子丛，$`H=c_1(\det S^*)`$，$`d=kq`$。在大胞腔取列矩阵 $`U=\binom{I}{X}`$（矩阵 $`X`$ 的形状为 $`q\times k`$，指标与算符记号转置）。单激发指数同时对两个自旋使用 $`U`$，按自旋分块后每个非零坐标是两个 Plücker 子式 $`p_Ip_J`$，带一个固定排序符号。由 FS 定理 4.8，射影闭包为 $`\nu_2(G)`$，取其真实线性张成空间 $`\mathbb P^{N-1}`$。维数 $`d`$，次数

```math
\deg V=2^d D,\qquad D=d!\prod_{i=0}^{k-1}\frac{i!}{(q+i)!}.
```

$`k=m`$ 时只有参考点，次数和两类根数均为 1，以下默认 $`1\le k<m`$。

## 2. 无平方首项的约化二次 Gröbner 基

以严格递增的 $`k`$ 元组为列，列的偏序按逐分量比较，字典序作为线性扩张，$`\iota`$ 为它的编号。取所有 $`A\le B`$ 的变量 $`y_{AB}\mapsto p_Ap_B`$。这是极小线性坐标，因为 Grassmannian 的标准单项式定理给出任意次数的链单项式基，见 [Bruns–Vetter，定理 4.3](https://www.home.uni-osnabrueck.de/wbruns/brunsw/detrings.pdf)。使用未消去冗余的对称张量坐标时，应先加所有线性 Plücker 关系再消去不可比较的列对。

**先行工作与本文范围。** [Shibuta，p.904](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-55/issue-3/Toric-ideals-for-high-Veronese-subrings-of-toric-algebras/10.1215/ijm/1369841790.pdf#page=10) 已讨论无平方初理想向 Veronese 逆像理想的传递。[Constantinescu 定理 3.1、3.3](https://arxiv.org/abs/1201.2851) 讨论离散直化代数和 Hibi 环的二次 Veronese 直化结构。以下具体给出单态像在去掉线性冗余后的列对坐标中的排序、可执行的约化基构造和逐项证明。一般存在性的首创性不在本文断言范围内。

**算法。** 对二次单项式先把四列作通常 Plücker 直化，得到链 $`A\le B\le C\le D'`$ 的线性组合。每一链替换为 $`y_{AC}y_{BD'}`$。若输入已是这种交错形式则跳过，否则取原单项式减去所得组合。所得集合是约化 Gröbner 基，首项无平方。这里的“无平方”仅断言首单项式平方自由。

**项序及证明。** 依次比较总次数、全部列平铺后按字典序排序的列表、各变量第一列编号之和、各变量两列编号差的平方和，最后用任意单项序破同分，较大者为首项。第二关键字等价于在从小到大排列的列直方图上比较负计数的字典序，故每个关键字均相容于乘法，同次只有有限多项。两列不可比时，取字典序较小列 $`A`$ 和较大列 $`B`$，令 $`h`$ 为首个 $`A_h>B_h`$ 的位置。对 $`A_h,\ldots,A_k,B_1,\ldots,B_h`$ 作交错洗牌，前缀与后缀固定。这是 $`k`$ 维空间中 $`k+1`$ 个向量的全交替关系。除原项外，每个非零项至少一个新列字典序严格小于 $`A`$，故第二关键字下降。对于同样的四列，连续配对 $`AB,CD'`$ 的第一列编号和更大（除非等于交错配对）。嵌套配对 $`AD',BC`$ 的平方和比交错配对多 $`2(\iota(B)-\iota(A))(\iota(D')-\iota(C))`$，等号时单项式不变。因此首项确是被替换项，平方 $`y_{AB}^2`$ 自动交错，绝不被替换。

所有两两交错的 $`e`$ 个因子可按第一列、再按第二列排序，第一列整体在第二列之前，且两行各自成链。反过来任意 $`2e`$ 列链按前半与后半逐列配对产生唯一这种单项式。故未被首项整除的单项式映为标准基，证明理想、初理想及约化性。特别地

```math
\dim (\mathbb C[V])_e=\prod_{1\le i\le k<j\le m}\frac{2e+j-i}{j-i},\qquad
\#\text{极小二次式}=\binom{N+1}2-\prod_{i\le k<j}\frac{4+j-i}{j-i}.
```

该环是正常 Cohen–Macaulay 的 Grassmannian 环的二次 Veronese 子环。正规性亦由取正负号群不变量得到，Cohen–Macaulay 性可由取偶次数的局部上同调或 Veronese 定理得到。簇本身光滑。

[脚本](../scripts/veronese_gb.py) 输出完整基。[JSON 格式](../results/gb_2_4.json) 中 brackets 是底标从零开始的列，variables 的两个整数是列编号，basis 内每条的三元组为两个变量编号和有符号整数系数，第一项为首项。逐条把两对括号还原为行列式，完整展开核验。没有以有限域零余式作证明。

## 3. 一般对称矩阵与物理积分的两个顶陈数

记 $`\Gamma\subset G\times\mathbb P^d`$ 为 $`(\operatorname{im}U,[1:X])`$ 图闭包，$`L`$ 为第二因子超平面类。保留参考和单激发行。在归一化图上该列为 $`[1:X]`$，常数来自单激发态范数时作同步基变换。在整个 $`G`$ 上，原投影坐标有共同因子 $`p_0`$，消去后为 $`p_0`$ 和一级 Plücker 子式，仍在占据投影降秩至少二处有基底。图记录了全部极限方向。对称 $`H_{\mathrm{el}}`$ 的参数空间、以及下面的物理积分参数空间，均在复数域取非空 Zariski 开集。“谱简单”本身不足以保证每个具体矩阵都给一般根数。

**稠密族。** 一般复对称矩阵和一般无限制矩阵都给

```math
N_{\rm dense}=\sum_{i=0}^d 2^i g_i,\qquad
g_i=\int_\Gamma H^i L^{d-i}.
\tag{1}
```

这是 [图计数引理](CCSD_GEOMETRY.md) 应用于状态类 $`2H`$。$`g_d=D`$，$`g_0=1`$，$`\sum_i g_i`$ 是单份 Plücker 嵌入的 CC degree。把 $`2^d`$ 提到求和号外会给错误结果。

**物理族。** 取独立对称单电子积分 $`h`$ 及八重对称的空间二电子积分 $`v`$，化学家指标次序 $`v_{abjr}=(ab|jr)`$，复化而不加具体分子的轨道实现约束。令 $`J=(I,0), P=UJ`$。单激发残差为

```math
(-X,I)F(P)U,\qquad
F(P)_{ab}=h_{ab}+\sum_{jr}(2v_{abjr}-v_{arjb})P_{rj}.
```

推导如下。单电子基变换 $`g=\left(\begin{smallmatrix}I&0\\X&I\end{smallmatrix}\right)`$ 同时作用于两个自旋的产生算符，湮灭算符按逆变换作用；$`\exp(T_1)`$ 正是它的外幂。左乘逆变换消去单激发方程的能量行，相当于取变换后哈密顿量在参考态与单替代态间的矩阵元。单体给 $`g^{-1}hg`$ 的虚占据块。两体正规乘积在两个 Slater 行列式间只差一个替代，剩下一对指标在共同占据空间收缩。直接项的自旋有两种，交换项因同自旋仅一种且因交换有负号。两种选择哪一个电子被替代的贡献抵消两体因子 $`1/2`$。共同收缩为 $`g\,\mathrm{diag}(I,0)\,g^{-1}=P`$，外面两个自由指标给所示左、右因子。两个自旋投影成单态只差同一非零范数系数。

将 $`[u:X]`$ 看作图的第二坐标，令 $`M=\left(\begin{smallmatrix}uI&0\\X&0\end{smallmatrix}\right)`$。$`u h+F_v(M)`$ 作用于 $`S`$ 再投到商丛，得到 $`TG\otimes\mathcal O(L)`$ 的全局截面。若 $`X\ne0`$，$`M`$ 的对称与反对称部分均非零。取允许的积分 $`v=w^{\otimes4}`$ 可得到 $`(w^tMw)ww^t`$，这张成全部对称矩阵。取 $`(aa^t)\odot(bb^t)`$ 后，交换项的反对称部分为非零常数乘 $`(a^tMb-b^tMa)(ab^t-ba^t)`$，它们张成反对称商。均因标量非零的参数稠密而成立。故可得到全部线性算子，在切空间上满射。$`X=0`$ 时必为参考点，$`h`$ 的虚占据块足够。因此在**图边界也逐点满射**，同一关联维数论证排除边界、得到一般互异根。由此

```math
N_{\rm phys}=\int_\Gamma c_d(TG\otimes\mathcal O(L))=
\sum_{i=0}^d\int_\Gamma c_i(TG)L^{d-i}.\tag{2}
```

两种公式对 $`k\leftrightarrow m-k`$ 不变，因对偶 Grassmannian 同构传递切丛及 $`H`$，大胞腔矩阵变为负转置，线性传递 $`L`$。因此以下均取 $`a=\min(k,m-k)`$、$`b=\max(k,m-k)`$、$`d=ab`$。

## 4. Schubert 求值公式

记矩形中分拆 $`\lambda=(b\ge\lambda_1\ge\cdots\ge\lambda_a\ge0)`$，$`p_i=\lambda_i+a-i`$，$`h=|\lambda|`$。以 $`x_i`$ 表示 $`S^*`$ 的根，$`\Delta(x)=\prod_{i<j}(x_i-x_j)`$，负下标二项式为零。定义

```math
A_\lambda=\det_{1\le i,j\le a}
  \binom{\min(b,p_i)}{p_i-a+j},
\qquad
f^\lambda=\frac{h!\prod_{i<j}(p_i-p_j)}{\prod_i p_i!},
```

```math
B_\lambda=[x_1^{p_1}\cdots x_a^{p_a}]
\frac{\Delta(x)\prod_i(1+x_i)^m}{\prod_{i<j}(1-(x_i-x_j)^2)} .
```

**定理。** 有限整数式

```math
g_h=\sum_{|\lambda|=h} A_\lambda f^\lambda,\qquad
N_{\rm phys}=\sum_{\lambda\subset b^a} A_\lambda B_\lambda
\tag{3}
```

给出全部多次数及物理根数。后一式只需有理函数在每个变量截至 $`m-1`$ 次的 Taylor 展开，分母因子可逐个用整数递推计算。

**证明。** 对任意 Schubert 类 $`\sigma_\lambda=s_\lambda(S^*)`$ 有

```math
\int_\Gamma \sigma_\lambda L^{d-h}
=\deg\big(\text{该 Schubert 簇在普通矩阵大胞腔中的仿射锥}\big)=A_\lambda.
```

解释第一等号。先按一般完全旗取 Schubert 簇。群 $`\mathrm{GL}_m`$ 在 $`G`$ 上传递，关联维数给出图边界与此条件的交维数至多 $`d-h-1`$，再用 $`d-h`$ 个一般 $`L`$ 切割避开。开图按泛横截性正常计数。一般旗的前 $`a`$ 维空间与虚空间互补。保持虚空间的块下三角群在这些旗上传递，且在矩阵图上作可逆仿射变换，在第二因子延拓为射影线性变换。可用它把一般旗化为先占据、后虚的标准旗。此时秩条件按 $`X\mapsto tX`$ 齐次，仿射开图的次数即相应锥的重数，包括零维锥按 1 计。没有直接假定一个特殊旗的切割与投影处处横截。

对第二等号，用一维环面在占据、虚空间的权分别取 $`0,1`$。在参考点限制 [Kempf–Laksov 公式，Anderson–Fulton 第 9 章定理 2.2](https://people.math.osu.edu/anderson.2804/ecag/bookECAG.2021.8.31.pdf#page=150)。第 $`i`$ 行使用的总陈类为 $`c(Q-F_{b+i-\lambda_i})`$，其中 $`Q`$ 是 Grassmannian 商丛，$`F`$ 为标准旗。其限制为 $`(1+t)^{\min(b,p_i)}`$，取第 $`\lambda_i-i+j`$ 项。所得是 $`t^h A_\lambda`$。在所有权均为 1 的矩阵空间中，余维 $`h`$ 的齐次锥的等变类正是 $`\deg(\text{锥})\,t^h`$。例如将锥平坦退化为单项理想，顶维坐标子空间带长度的和给次数，每个子空间的等变类为 $`t^h`$。这一计算也与 [Rosenthal–Zelevinsky 的 Schubert 重数公式](https://arxiv.org/abs/math/9901057) 相联系。

最后用 Pieri 法则展开 $`H^h`$ 得标准杨表数 $`f^\lambda`$。而 $`TG=S^*\otimes Q`$，在 $`K`$ 群中等于 $`m S^*-S^*\otimes S`$，所以总陈类为 (3) 的有理函数去掉 $`\Delta`$。乘交错行列式后提取严格下降幂次，得到陈类的 Schur 系数 $`B_\lambda`$。超矩形项在 Grassmannian 上为零。代回 (1)、(2) 即证。

## 5. 稠密族的阶乘行列式

令 $`E_j(t)=\sum_{i=0}^j t^i/i!`$，$`C=\prod_{i=0}^{a-1}i!(b-a+i)!`$。则

```math
\boxed{\ \sum_{i=0}^d g_i\frac{t^i}{i!}
= \frac1C\det_{0\le i,j<a}
  \big[(b-a+i+j)!\,E_{b-a+i+j+1}(t)\big].\ }\tag{4}
```

因此 $`N_{\rm dense}`$ 只需将第 $`i`$ 个普通幂系数乘 $`i!2^i`$ 再求和。行列式尺寸只依赖较小的一侧。这里给出与 §4 独立的证明和 [计算实现](../scripts/rccs.py)。

[Feigin–Makhlin，推论 3.4](https://arxiv.org/pdf/2610.40891#page=12) 给出该图坐标环双次 $`(t,u)`$ 的维数，取非负整数 $`t,u`$，Plücker 次在前。确实，图上取 $`t`$ 次完整楔坐标与 $`u`$ 次参考及单替代坐标所成的函数空间，对偶即这些向量张量幂的大胞腔轨道线性张成空间，正是该文的循环积。根据推论，维数为

```math
\sum_{\lambda:\ell(\lambda)\le a,\ \sum_j(\lambda_j-t)_+\le u}
\dim S_\lambda\mathbb C^a\,\dim S_\lambda\mathbb C^b.
```

分拆条件等价于该文的前缀支配，因为最大前缀超量等于正部之和。也可在 [Feigin 2024](https://arxiv.org/abs/2403.10074) 的图 Hilbert 函数框架中理解此步。

将两次数同乘整数 $`n`$ 并除以 $`n^d`$，令 $`n\to\infty`$。一边由多重 Hilbert 多项式给 $`\sum_i g_i t^i u^{d-i}/(i!(d-i)!)`$。另一边 Weyl 维数积的最高项为 $`\Delta(x)^2\prod x_i^{b-a}/C`$，总次数 $`d-a`$。取 Riemann 和，放宽到不排序坐标后需除 $`a!`$。因此对任意非负实数 $`t,u`$ 有

```math
\sum_i g_i\frac{t^i u^{d-i}}{i!(d-i)!}
=\frac1{a!C}\int_{x_i\ge0,\ \sum(x_i-t)_+\le u}
\Delta(x)^2\prod x_i^{b-a}\,dx .
```

先对有理数按同次性成立，再由连续性延拓。乘 $`e^{-u}`$ 对 $`u\in[0,\infty)`$ 积分，区域条件变为可分权重 $`\prod e^{-(x_i-t)_+}`$。展开两个 Vandermonde 并逐项积分（Andréief 恒等式），$`a!`$ 抵消，单变量矩为

```math
\int_0^\infty x^n e^{-(x-t)_+}\,dx=n! E_{n+1}(t).
```

于是得到 (4)。特别地 $`a=1`$ 给 FS 定理 4.10；$`a=2`$ 时右端为

```math
b E_{b-1}(t)E_{b+1}(t)-(b-1)E_b(t)^2 ,
```

所以 $`0\le i\le2b`$ 时

```math
g_i=\sum_{j=\max(0,i-b)}^{\min(b,i)}\binom ij
   -b\binom ib+b\binom i{b+1}.
\tag{5}
```

## 6. 固定电子对数的精确渐近常数

固定 $`a`$，$`b\to\infty`$。有

```math
\boxed{\displaystyle
\frac{N_{\rm dense}}{\deg V}\ \longrightarrow\
\frac{\det_{0\le i,j<a}\left[(i+j)!
 \left((-1)^{i+j}+(2a-1)^{-(i+j+1)}\right)\right]}{\prod_{i=0}^{a-1}(i!)^2}.}
\tag{6}
```

前四项为 $`2`$、$`160/81`$、$`3850416/1953125`$、$`65471881248768/33232930569601`$。

令 (4) 的多项式为 $`P_b`$。把 $`P_b(b/z)`$ 除以最高项 $`D(b/z)^d/d!`$，所得多项式为

```math
\sum_{j=0}^d \frac{g_{d-j}}{D}\frac{d(d-1)\cdots(d-j+1)}{b^j}\,z^j.
```

在 §5 最后一个多重积分中换元 $`x_i=(b+y_i)/z`$。归一化后就等于矩行列式 $`\det M_b(z)/\det M_b(0)`$，其中 $`(i,j)`$ 元对 $`n=i+j`$ 为

```math
\int_{-b}^0 y^n(1+y/b)^{b-a}dy
+\sum_{\ell=0}^{b-a}\binom{b-a}\ell b^{-\ell}(n+\ell)!\,z^{n+\ell+1}.
```

第一项为 $`(-1)^n b^{n+1}n!(b-a)!/(b-a+n+1)!`$。故逐系数极限为

```math
n!\left((-1)^n+(z/(1-z))^{n+1}\right).
```

常数矩行列式极限 $`\det((i+j)!)=\prod(i!)^2`$，由 Pascal 矩阵分解或 Vandermonde 卷积可得。于是每个固定 $`j`$ 的 $`g_{d-j}/D`$ 有极限，为上述归一化行列式极限的 $`z^j`$ 系数再除以 $`a^j`$。由图上 $`H-L`$ 有效（一级 Plücker 截面相对于方向线的比例），有 $`0\le g_{d-j}/D\le1`$。对 $`\sum_j 2^{-j}g_{d-j}/D`$ 用几何级数支配，极限可逐项求得，代 $`z=1/(2a)`$ 即 (6)。该证明不以大样本拟合为依据。

## 7. 两对电子的物理闭式

**定理。** 对 $`k=2,\ m\ge4`$ 或其粒子空穴对偶，

```math
\boxed{N_{\rm phys}(2,m)=4^m-2m\,3^{m-1}+(m-4)2^{m-1}+1.}\tag{7}
```

因此物理数渐近于 $`4^m`$，而稠密数渐近于 $`(160/81)\,4^{m-2}\mathrm{Cat}_{m-2}`$。$`m=3`$ 属于一空穴对，代入 (7) 也正确。

证明。令 $`b=m-2`$，$`C(x,y)=(x-y)(1+x)^m(1+y)^m/(1-(x-y)^2)`$。在 (3) 中记严格降序幂为 $`p>q`$。$`p\le b`$ 时 $`A_\lambda=p-q`$，$`p=b+1`$ 时 $`A_\lambda=1`$。由 $`C`$ 反对称，所求数是

```math
\sum_{p,q=0}^b p[x^p y^q]C+\sum_{q=0}^b[x^{b+1}y^q]C .
```

写作 $`\mathrm{Res}_{x,y=0}\ C(x,y) K_1(x) K_0(y) dx\,dy`$，其中负幂部分满足

```math
K_0(x)=\frac{x^{-b-1}}{1-x},\qquad
K_1(x)=K_0(x)\left(b+\frac1x-\frac1{1-x}\right).
```

非负幂不影响留数。反对称化 $`K_1K_0`$ 后，令 $`x=X/(1-X),\,y=Y/(1-Y)`$。设 $`T=X+Y,z=XY`$，

```math
A=1+6z+z^2-2(1+z)T,\quad B=1-2T+4z,\quad C_0=1-T+z .
```

直接换元包括两个微分因子，得

```math
N_{\rm phys}=[X^{m-1}Y^{m-1}]F,\qquad
F=-\frac{(T^2-4z)(B+z)}{2AB^2 C_0}.
```

取对角生成函数相当于 $`Y=z/X`$ 取 $`X`$ 的常数项。分式分解为

```math
F=\frac{\alpha}{A}+\frac{\beta}{B}+\frac{\gamma}{B^2}+\frac{\delta}{C_0},
```

```math
\alpha=-\frac{(1-z)^2}{(1-3z)^2},\quad
\beta=\frac{7-53z+140z^2-128z^3}{4(1-2z)^2(1-3z)^2},\quad
\gamma=-\frac{(1-4z)^2}{4(1-2z)(1-3z)},\quad
\delta=-\frac{1-3z}{2(1-2z)^2}.
```

对 $`a_0-c_0(X+z/X)`$ 的倒数，二项级数给常数项 $`(a_0^2-4c_0^2z)^{-1/2}`$，取常数为 1 的平方根分支。对 $`a_0`$ 负求导给倒数平方的常数项。因此上述四个分母倒数的常数项依次为

```math
(1-z)^{-2},\quad(1-4z)^{-1},\quad
(1+4z)(1-4z)^{-3},\quad(1-z)^{-1}.
```

代回并合并，

```math
\operatorname{Diag}F=
\frac4{1-4z}-\frac2{(1-3z)^2}-\frac4{1-2z}+
\frac1{(1-2z)^2}+\frac1{1-z}.
```

取 $`z^{m-1}`$ 即得 (7)。[符号恒等式](../scripts/physical_diagonal.py) 将上述有理式通分逐项核对。

## 8. 数据与交叉核对

| $`(k,m)`$ | 维数 | 射影次数 | 极小二次式 | 稠密 CC | 物理 CC |
|---|---:|---:|---:|---:|---:|
|1,4|3|8|20|15|15|
|2,4|4|32|105|61|41|
|2,5|6|320|785|621|231|
|2,6|8|3,584|3,801|6,997|1,245|
|2,7|10|43,008|14,014|84,213|6,371|
|2,8|12|540,672|42,756|1,060,565|31,057|
|3,6|9|21,504|11,284|41,983|3,483|
|3,7|12|1,892,352|95,599|3,704,387|47,979|
|4,8|16|1,574,436,864|1,323,882|3,086,779,545|1,678,801|

[精确表](../results/rccs.csv) 和 [逐项多次数](../results/rccs.json) 中所有稠密数据同时按 (3)、(4) 计算。$`a=2`$ 再用 (5)、(7) 对照。bott_check 为真的行，另在占据投影的行列式降秩解消上逐不动点计算 $`g_i`$ 与 (2)，方法出自前述 [已有图定位证明](https://github.com/CXY-one/spin-adapted-cc-geometry/blob/3305182635cab78dcf88cdf93b11da70a743d663/docs/CCS.md)。该项复算改变整数权及枚举实现；本文主要证明不依赖这一解消或旧代码。
