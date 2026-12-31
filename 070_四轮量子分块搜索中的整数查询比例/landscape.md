# 分块量子搜索的文献核对与有限规模问题

2026 年 12 月 29 日，供本地复核。RuoyuLiu，下文明确区分原文已经证明的结果、原文的猜想和本次推论。

## 核心结论

[Moenius，Zenodo 预印本 v1.2，2026 年 12 月 21 日](https://zenodo.org/records/25481936) 的第 2.1、6.1、6.4 节与[本阶段计划](plan.md)完全对应。该文的 \(n\) 等于本计划的块长 \(b\)，\(N=Kb\)，错误上限 \(\varepsilon=1-P\)。定理 6.7 已给出任意算法、固定 \(K\)、固定错误上限下的精确首项。如果采用 \(\sqrt b\) 作单位，系数为 \(\sqrt K\,V_K(\varepsilon)\)。重推这条曲线、最佳读出、最优切换点或局部搜索的临界错误率，都不能作为首次发现。

本次核对的关键线索来自 [Senge 的 LAIF 仓库，参考文献 6](https://github.com/ssenge/LAIF/blob/a444b1c7828258c31609ca538b0b654c45b82bb2/laif/partial-search-constant/README.md#references)。该处链接的是[跨版本 DOI](https://doi.org/10.5281/zenodo.25436454)。以下定位以 [Moenius 主文 v1.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf) 及其[补充材料](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf)为准。两篇最新的直接相关稿件均按公开预印本对待。

## 同一模型下的已有结论

主文第 4 页允许自适应叠加位查询、任意可分辅助空间、中间测量、依观测结果分支和提前停止。每个输入的每条分支至多进行 \(T\) 次查询。任务是在 \(K\ge2\) 个已知等长块、\(b\ge2\)、恰有一个标记的承诺下输出正确块。第 5 节另计零错误的期望查询数，这种代价与这里的路径上限分开。

- **一般算法的最优测量。** [主文引理 6.1 和命题 6.2，第 19–20 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=19) 把任意算法约化到三层质量 \(p_0,p_1,p_2\) 的有限维优化。令 \(a_i=\sqrt{p_i}\) 及 \(v=a_0-a_1/\sqrt{K-1}\)。所有末态的平均成功率均不超过 \(1-(K-1)v^2/K\)。置换对称的 Gram 矩阵可在每个输入同时达到此值。因此平均错误和最坏输入错误在优化后相同。它并不保证任取一种地址测量都可达到这一上界。
- **固定错误。** [主文第 22–23 页，定理 6.5、命题 6.6、定理 6.7](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=22) 及[补充材料 S.5，第 8–9 页](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=8) 给出
  \[
      \lim_{b\to\infty}\frac{T_\varepsilon(Kb,K)}{\sqrt{Kb}}=V_K(\varepsilon),
      \qquad 0\le\varepsilon<(K-1)/K.
  \]
  \(V_K\) 连续严格递减，在随机猜测的错误率处延拓为零。小错误时 \(V_K(\varepsilon)=V_K(0)-\sqrt\varepsilon/2+O_K(\varepsilon)\)。令 \(\nu=\sqrt{K\varepsilon/(K-1)}\)，\(m_K=(K-2)/(K-1)\)，\(\varepsilon_K=(K-2)^2/[K(K-1)]\)。当 \(\nu\ge m_K\) 时从头使用局部搜索，
  \[
      V_K(\varepsilon)=\frac{1}{2\sqrt K}
              \arccos\!\frac{K\nu-K+2}{2}.
  \]
  当 \(\nu<m_K\) 时先全局后局部，命题 6.6(a) 给出唯一最优切换参数 \(c^*(\nu)\)。这里改变错误上限通常也改变切换点。
- **反过来固定时间。** 对 \(T/\sqrt N\to t\in(0,V_K(0))\)，最大最坏输入成功率趋于 \(1-V_K^{-1}(t)\)。这是定理 6.7 的直接推论。在逆函数对应错误率的两侧各取一个固定错误，定理给出的两条查询阈值最终将 \(T\) 夹在中间，再让两侧错误靠近。\(t=0\) 和 \(t\ge V_K(0)\) 的极限同理由单侧夹逼及随机猜测、成功率至多一分别得到 \(1/K\) 和 \(1\)。在精确阈值处成功率趋于一并不蕴含每个有限规模都能零错误。
- **有限规模。** [定理 6.8，第 23 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23) 已证明 \(K=2\) 时，对所有 \(b\ge2\) 和 \(0\le\varepsilon<1/2\)，最优深度等于 \(\lceil\arccos(\sqrt{2\varepsilon})/(2\arcsin(1/\sqrt b))\rceil\)。对更多块，命题 6.2 仍是精确的有限维刻画。主文第 7 节集中研究零错误深度，[第 8 节问题 3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28) 将 \(K\ge3\) 的有限规模有界错误列为后续问题。
- **形式化范围。** [Moenius 的 Lean 说明，Paper 3](https://github.com/doubleMcyber/query-complexity-lean#paper-3-partial-search-with-a-fixed-number-of-blocks) 列出最优读出和连续最优值的闭式计算等已形式化部分。本文只核对原文及证明范围，没有重新编译这些证明。

**如何评价本地的有限维约化。** [主文定义 2.1、命题 2.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5) 每轮选一个实对称的三阶半正定矩阵，命题 6.2 给出有界错误版目标。故一般算法到三层质量的精确约化已有明确出处。[本地读出推导](readout.md) 的差异应具体核对为每步秩一代表、二阶锥约束及辅助空间大小。讨论秩一时还需交代与 Senge 引理 F 的反射分解的关系。

## 其他相关工作

| 来源及定位 | 模型与断言 | 与本问题的关系 |
|---|---|---|
| [Grover 与 Radhakrishnan，第 4 节定理 2](https://arxiv.org/pdf/quant-ph/0407122#page=10) | 固定块数，错误 \(O(N^{-1/4})\)，给出首项下界 \((\pi/4)(1-1/\sqrt K)\) | 控制的是趋零错误 |
| [Jiang 等，arXiv:2603.01462v2，第 III 节、第 IV.A 节定理 1、式 (33)](https://arxiv.org/html/2603.01462v2#S4.SS1) | 在全局、局部 Grover 迭代序列中数值比较。定理 1 明列 GRK 序列最优假设，并取 \(b,K\) 同时很大 | 对指定序列族的成功率分析，未证明一般量子算法上界。第 IV.B 节另优化期望次数 |
| [Zhang 等，arXiv:2604.15886v2，第 3.1、6.2、7 节](https://arxiv.org/html/2604.15886v2#S6.SS2) | 全局、局部两个生成元的连续控制，终点要求非目标块振幅消失。定理 6.3–6.4 讨论正则正常极值轨迹的切换结构 | 目标和容许操作均受限，结论不涵盖全部固定错误算法 |
| [后续电路深度研究，arXiv:2609.28147v1，第 III–V 节](https://arxiv.org/html/2609.28147v1#S4) | 比较交替迭代和 GRK，优化独立重复时每次成功的期望电路深度 | 与单次算法所有分支的查询上限不同 |
| [Senge，Hexagon 2612.04929v1，第 7–8 节](https://hexagonmath.org/pdf/2612.04929v1#page=12) | 任意算法。引理 D 给出误差终点条件，引理 F 将一次查询嵌入恰长 \(\arcsin(1/\sqrt b)/\sqrt K\) 的连续可行路径。定理 5 给出零错误下界及带误差损失的下界 | 误差项在错误趋零时消失。固定错误有一般下界，原文没有给出匹配的整条固定错误曲线 |
| [LAIF，partial-search-constant 的 Scope、Lean 与 Theorem 5](https://github.com/ssenge/LAIF/blob/a444b1c7828258c31609ca538b0b654c45b82bb2/laif/partial-search-constant/README.md#scope) | 说明定理 4 在错误 \(1/3\) 时不足以给出有用的界，另有较弱的角度下界。形式化检查覆盖零错误和趋零错误的主要结论 | 软件说明并未宣称证明一般固定错误的匹配界。不能把有限样本的半正定规划值当作连续曲线的证明 |

## 可单独验证的有限规模推论

以下是本次对两篇预印本的合并推论。这里只讨论 \(K\ge3,\ b\ge2\)，记 \(\beta=\arcsin(1/\sqrt b)\)，\(\theta=2\beta\)。[Moenius 猜想 6.9](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23) 讨论
\[
v_T=\frac{K-2+2\cos(T\theta)}K .
\]
其按深度的断言需要限制到首次达到临界点之前。仅用 \(v_T\ge m_K\) 会包含后续周期。例如 \(K=3,b=2,T=4\) 时 \(v_T=1\)，代入给出错误 \(2/3\)，而一次局部迭代并做下述读出就只有 \(2/27\) 的错误。允许提前停止，也可补空查询。

**下界。** 对任意 \(0\le\varepsilon<(K-1)/K\)，Senge 引理 F 逐次拼接，给出历时 \(T\beta/\sqrt K\) 的可行路径。其坐标 \(p,s,r\) 等于 Moenius 的 \(a_0,a_1/\sqrt{K-1},a_2\)。由引理 6.1，末端必满足 \(|p-s|\le\nu\)。在第一次 \(p-s=\nu\) 处截断，之前均有 \(p\ge s\ge0\)。令 \(u=p+s,\ v=p-s\)，则 \(|\dot u|+|\dot v|\le4r\)。这正是 [Moenius 补充材料 S.5](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=8) 中从 \((1,1)\) 到 \(v=\nu\) 的路径不等式所需条件。其缩放 \((u,v)\mapsto\rho(u,v)\)、目标 \(\rho\nu\) 处理 \(r=0\) 边界。这里直接应用连续路径不等式，避开仅对极限成立的紧性步骤。因此有有限规模界
\[
T_\varepsilon(N,K)\ \ge\
\left\lceil \frac{\sqrt K}{\beta}\,V_K(\varepsilon)\right\rceil .
\]
当 \(\varepsilon\ge\varepsilon_K\) 时，右端化为 \(\lceil\arccos((K\nu-K+2)/2)/\theta\rceil\)。

**达到性和适用范围。** 从全库均匀态开始，做 \(T\) 次局部 Grover 迭代，再做一次不含查询的全库均匀态反射 \(2|s_N\rangle\langle s_N|-I\)，最后测量块名。目标块均匀分量变成 \(\cos(T\theta)/\sqrt K\)，其余块的均匀分量仍为 \(1/\sqrt K\)。反射后每个非目标块的均匀分量为 \(v_T/\sqrt K\)，故每个输入的错误都是 \((K-1)v_T^2/K\)。

令 \(\alpha=\arccos((K\nu-K+2)/2)\)。对 \(\nu\ge m_K\)，有 \(\alpha\le\arccos(m_K/2)\le\pi/2\)，又有 \(\theta\le\pi/2\)。选 \(T=\lceil\alpha/\theta\rceil\) 时 \(T\theta\in[\alpha,\pi]\)，故 \(v_T\le\nu\)。同时 \(v_T\ge(K-4)/K\ge-m_K\ge-\nu\)。于是上述有限规模下界在整段 \(\varepsilon_K\le\varepsilon<(K-1)/K\) 取等号。等价地，在
\[
0\le T\theta\le\arccos(m_K/2)
\]
内，最小错误恰为 \((K-1)v_T^2/K\)。在 \(T=0\) 时由随机猜测成立。对其余深度若能更好，取一个严格更小的容许错误代入下界，由 \(V_K\) 严格递减即矛盾。这里没有断言更晚的全部深度也由纯局部算法达到。

本次查阅了 arXiv、Hexagon 的相关原文、两份公开代码库和 Zenodo 的指定版本。以上推论给出对照这些原文可以复核的有限规模改进，不据检索结果判断全球首创，也不据此宣称已解决三块以上全部有限规模情形。
