# 证明目录

[English index](README.md) · [英文首页](../README.md) · [中文研究报告](../README_ZH.md) · [形式化范围](../FORMAL.md) · [修订记录](../REVISIONS.md)

各章文稿均在复数域上展开。自旋轨道章节均按单个自旋轨道计数；自旋适配章节按空间轨道计数。所有 CC degree 计数均将参考行列式系数归一化为 1。

## 四电子单双激发（CCSD）

| 文稿 | 核心问题 | 计算与数据证书 |
|---|---|---|
| [保留坐标、七轨道与一般三次式](CCSD_GEOMETRY.md) | 哪张图对应稠密矩阵根数？一般轨道数下需要多少条三次式？ | [三次关系空间](../results/ccsd_cubics.json) |
| [八轨道图多次数](CCSD_48.md) | 仿射交数如何延拓到无穷远并给出精确总根数？ | [交数逐项表](../results/ccsd48.csv) |
| [缺级模型 {1,2,4} 的生成元次数](LEVELS_124.md) | 46 条与 120 条极小生成元分别位于哪些次数？ | [四次分块证书](../results/levels124.json) |
| [34 次极小生成元](CCSD_DEGREE34.md) | 为什么 63 条三次式不足以生成完整 CCSD 素理想？ | [行列式见证](../results/degree34.json) |
| [正规性与奇点维数](CCSD_NORMALITY.md) | 两个局部光滑分支在哪里会合并破坏 $`S_2`$？ | [精确局部矩阵](../results/ccsd_branches.json) |
| [待证的零块表达式](BLOCK_48.md) | 哪些边界贡献尚未完成严格证明？ | [候选数据（未证）](../results/block48.json) |

## 自旋适配模型

| 文稿 | 主题 | 计算与数据证书 |
|---|---|---|
| [自旋适配单激发（RCCS）](SPIN_ADAPTED.md) | 二次 Veronese 嵌入、排序项序与精确求和 | [RCCS 数据表](../results/rccs.csv) |
| [留数与渐近式](RCCS_RESIDUES.md) | 整数底数与固定电子对数的两项精确渐近 | [符号闭式表](../results/rccs_closed_forms.json) |
| [自旋适配纯双激发（RCCD）](RCCD.md) | 自旋投影、奇点结构与物理根数 | [五轨道 RCCD 结式](../results/rccd5_resultant.json) |
| [非正规局部模型](RCCD_LOCAL.md) | 局部整扩张与 $`S_2`$ 性质失败 | [切片恒等式](../results/rccd_local.json) |
| [最高维零纤维](RCCD_FIBER.md) | 支撑维数与 Segre 类修正 | [维度界数据](../results/rccd_tail.json) |
| [四空间轨道 RCCSD](RCCSD_24.md) | 能量铅笔与 620 个简单物理根 | [完整结式](../results/rccsd_resultant.json) |

## 自旋轨道纯双激发（CCD）与增长率

| 文稿 | 主题 | 计算与数据证书 |
|---|---|---|
| [六电子 CCD 与相邻完全交例](CCD_GEOMETRY.md) | Pfaffian 展开、二次关系与首次三次截断 | [二次关系块](../results/ccd_quadrics.json) |
| [四电子大轨道 CCD](CCD_LARGE.md) | 最高维零纤维分支与首次次数扣减 | [全部 Jordan 型](../results/large_ccd.json) |
| [一般主指数增长率](ASYMPTOTICS.md) | 加权参数化与张量轨道给出的上下界 | 书面论证 |

阅读八轨道计数时，建议先看首章的图计数引理，再看五次吹起推导。阅读自旋适配计数时，可从单激发一章的两类参数族入手。[文献查重记录](../LITERATURE.md) 明确区分了已发表数据、既有仓库证明以及本仓库新增的计算结果。
