# 不等长部分搜索的有限判定与连续主项，文献对照

RuoyuLiu，接续[宏观块计划](plan-unequal-continuum.md)。本地文献记录，待独立复核。以下页码从各 PDF 首页起算。

本卷的输入是唯一标记的位置，输出是其所在的已知块。各块长度 \(n_i\) 任意，\(N=\sum_i n_i\)。\(Q(n)\) 计标准单槽位查询的最坏次数，要求对每个输入都答对。与本卷最接近的结果分别涉及有限次数的精确判定、等长块的最优常数和连续时间查询模型。三者的量词与成本单位有差别。

## 1. 一般半正定规划已能判定任意分拆

Barnum、Saks、Szegedy 的固定次数半正定规划可参见 [Montanaro、Jozsa、Mitchison 第 6 页定理 4](https://arxiv.org/pdf/1111.0475#page=6)的布尔函数表述。对本章的多值输出，更直接的是 [Barnum 第 9 至 10 页定义 6 和定理 1](https://arxiv.org/pdf/quant-ph/0703141#page=9)，允许有限集合上的酉查询和输出函数。取每个标记位置对应的位查询组成输入集合，输出函数取块号，令误差为零，就有任意不等长分拆在指定次数下的充要判据。末态的 Gram 矩阵在不同输出之间全为零，因而可以正交读出块号。

**均值矩阵怎样出现。** 只对各块内部的置换独立平均，保持所有查询约束和正确输出。平均后的 Gram 矩阵在不同块之间元素恒定，在每个块内只有对角和非对角两种元素。若 \(b_i\) 是第 \(i\) 块的平均态，\(B_{ij}=\operatorname{Re}\langle b_i,b_j\rangle\)，则在各块归一化常数向量张成的子空间上，实 Gram 矩阵恰为 \((\sqrt{n_i n_j}\,B_{ij})_{ij}\)。每个非单点块的零和空间上只剩标量 \(n_i(1-B_{ii})/(n_i-1)\)，由该块的迹为 \(n_i\) 可知。可见一般规划与群平均已给出这种边界状态的参数化。[前卷第 1 节](capacity-unequal-literature.md)还记录了 [Moenius 对称承诺预印本第 5 至 6 页定理 A](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=5)的相关约化。本次未能重新打开这篇配套稿，上述解释直接从群平均得到。

[本卷有限步骤](capacity-continuum-finite.md)进一步消去逐地址的查询扇区变量。在一次查询前后写 \(r_i=1-B_{ii}\)，令 \(d_i\) 为该块均值改变量的平方长度。每轮只检验一个 \(2K\) 阶 Gram 条件和每块一个二阶条件，后者为
\[
 (\sqrt{r_i}-\sqrt{r'_i})^2
 \le (n_i-1)d_i\le
 (\sqrt{r_i}+\sqrt{r'_i})^2 .
\]
各块均值改变量彼此正交且能同时实现，是从必要条件回到算法的关键。这个消元和实现论证需单独核查。把固定次数判定写成半正定规划、用群平均得到均值矩阵这两点已有明确依据。

## 2. 等长块的常数与不等长块的已知界

- [Grover 与 Radhakrishnan 第 5 页第 2.2 节](https://arxiv.org/pdf/quant-ph/0407122#page=5)设 \(K\) 个块长度均为 \(N/K\)。[Zhang 与 Korepin 第 1 页](https://arxiv.org/pdf/1709.08230#page=1)研究多个目标在各块间分布不均，仍有 \(N=bK\) 且每块长 \(b\)。
- Moenius 的[部分搜索预印本第 5 至 6 页命题 2.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5)对 \(K\ge2\)、等块长 \(b\ge2\) 给出三层质量及三阶查询矩阵的精确判定。[第 2 页结果 1 和定理 3.1 的说明](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=2)给出固定 \(K\) 时零错误最坏次数 \(V_K\sqrt N+o(\sqrt N)\)，其中 \(V_K\) 是 Grover、Radhakrishnan、Korepin 算法的首项常数。该文另研究期望次数与容许误差，这些成本各有定义。
- Senge 的 [Hexagon 第一版第 1 至 2 页，特别是定理 5 的概述](https://hexagonmath.org/pdf/2612.04929v1#page=2)也取等长块。作者把单次查询嵌入二维控制过程，给出精确算法的有限下界 \(Q\ge\sqrt K\,\tau_*(K)/\arcsin(1/\sqrt b)\)。这里 \(\tau_*(K)\) 取同一等分常数。由下界向上取整不保证每个有限实例都可达。[版本记录](https://hexagonmath.org/2612.04929v1)标明第二版沿用这些定理，余项趋零的说法限定在固定 \(K\)。此文编号属 Hexagon。
- Moenius 的[第 21 页推论 6.3(a)](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21)确实涵盖不等长块。记 \(L=\max_i n_i\)，代入零误差得
\[
 Q\ge\frac{\arccos\sqrt{L/N}}{2\arcsin(1/\sqrt N)} .
\]
  [第 28 页第 8 节问题 5](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)专门指出这条界只使用最大块，而命题 2.2 的约化利用了等长条件。上述 Moenius 主文页码按本地保存的 2026 年 12 月 PDF 核对。

因此，等分情况下可做一项直接的一致性检查。若本卷的查询界成立，固定 \(K\) 并令 \(b\to\infty\)，由 \(V(b,\ldots,b)=\sqrt{Kb}\,V(1/K,\ldots,1/K)\) 及已有等分定理，必有 \(V(1/K,\ldots,1/K)=V_K\)。这是两个渐近式的推论，不能据此给非等分向量套用等分公式。

## 3. 连续时间的两种含义

[Mochon 第 3 至 4 页式 (6) 至 (11)](https://arxiv.org/pdf/quant-ph/0602032#page=3)已用正算子路径描述查询。取 \(O=\exp(-i\Delta H)\) 令 \(\Delta\to0\)，连续方程由对易子取偏迹得到。因而连续控制、矩阵路径和最短时间的观点早有先例。[Lee、Mittal、Reichardt、Špalek、Szegedy 第 10 页定理 4.10](https://arxiv.org/pdf/1011.3020#page=10)在有界误差下建立连续时间和离散查询的常数因子等价。由此不能推出零错误、系数为一且带次首项加性误差的比较。

[本卷连续问题](capacity-continuum-lower.md)保留完整位查询，以离散次数为时间单位，研究块长变化时的几何速度。其路径从全一均值矩阵到任意对角矩阵，几乎处处要求
\[
 \dot B=X+X^\top,\qquad
 \begin{pmatrix}
 B&X\\ X^\top&\operatorname{diag}\big(4(1-B_{ii})/n_i\big)
 \end{pmatrix}\succeq0 .
\]
本卷记这一最短时间为 \(V(n)\)，没有把它等同于某个固定归一化下的哈密顿量查询时间。

[离散化稿第 1 节](capacity-continuum-round.md)提出的具体比较为
\[
 V-\frac{\pi}{4}\sqrt K\le Q\le V+O\big(\sqrt K+(KV)^{1/5}\big),
 \qquad |Q-V|=O(N^{1/4}).
\]
这里第一对界在固定 \(K\) 时给出 \(O_K(N^{1/10})\) 的次数误差，第二条覆盖块数随 \(N\) 增长的情形。审阅时应分别检验逐轮插值、可行路径到有限查询的构造及末态严格正交。即使成立，这仍是变分表示和加性误差界。任意分拆的最优整数次数或 \(V\) 的普遍闭式仍需其他论证。

本次以不等长块、任意分拆、精确部分搜索、半正定查询规划和连续时间查询为线索检索公开网页及论文索引，并核对上列原文与本地记录。所查材料中未找到同时给出上述不等长逐轮条件与一致加性误差的既有定理。预印本版本、收录范围和检索用语都会影响结果，不据此判断首创或同行评议状态。
