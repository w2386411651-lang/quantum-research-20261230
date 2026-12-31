# 不等长部分搜索、空输入和精确定位的文献对照

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[不等长分块计划](plan-unequal-majority.md)、[空输入定位计划](plan-unequal-null.md)与[允许查询大块的计划](plan-unequal-threshold.md)。本地研究记录，待独立复核。页码从链接 PDF 的第一页算起。

**主要判断。** 已知结果合起来就能解决最大块占至少一半时的双块问题，并把任意细分的最少查询数压到相邻两个整数以内。文献中有精确区分空输入与单标记的公式，也有找到候选后再核验一次的定位算法。这里最值得分清的是三个输出要求及其对终态正交性的影响。本文把已有定理、直接推论和仍需独立证明的部分分列。

## 1. 对象与已有的分组结果

在 \(N=L+S\) 个地址中恰有一个标记。最大块有 \(L\) 个地址，其余 \(S\ge1\) 个地址按 \(\mathcal P\) 分块。用标准位查询 \(|j,b\rangle\mapsto|j,b\oplus x_j\rangle\)，每次一个槽，要求在每个输入上必然报对标记所在块。记最小最坏查询数为 \(Q(L,\mathcal P)\)。允许辅助空间、相干闲置与中途测量。以下不把期望代价与最坏查询数混用。

- Grover 与 Radhakrishnan 在[第 5 页 §2.2](https://arxiv.org/pdf/quant-ph/0407122#page=5)把地址写成块号与块内编号，每块都是 \(N/K\) 个地址。Zhang 与 Korepin 的 [“uneven distribution” 论文第 1 页](https://arxiv.org/pdf/1709.08230#page=1)也明定 \(N=bK\) 且各块等长，变化的是不同块内的标记个数。Senge [第 1 版第 1 页](https://hexagonmath.org/pdf/2612.04929v1#page=1)的节省常数同样针对等长块。
- Moenius 的 [*Optimal query complexity of partial search with a fixed number of blocks* 第 28 页 §8 第 5 问](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)明确列出不等长分块，指出其命题 2.2 的约化使用等长假设。[第 21 页推论 6.3(a)](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21)已适用于任意分块。令错误率为零得到
  \[
  Q(L,\mathcal P)\ \ge\
  \frac{\arccos\sqrt{L/N}}{2\arcsin(1/\sqrt N)} .
  \]
  原问题未指定 \(L\ge S\)，也没有提出本计划中空输入定位判据。
- Ito 与 Mori 的[第 3 页定义 6 至 8](https://arxiv.org/pdf/2107.03948#page=3)允许输出任意包含真实信道编号的集合，集合可不等长、可交叠。从[第 5 页定理 3](https://arxiv.org/pdf/2107.03948#page=5)也能推出上式。取均匀先验、参考信道为恒等、\(m=0\)。对任意探测态，令 \(p_j\) 为地址 \(j\) 且响应位在 \(|-\rangle\) 的概率。平均保真度为 \(\sum_j|1-2p_j|/N\ge1-2/N\)，故一步角至多 \(2\arcsin(1/\sqrt N)\)。零查询错误率为 \(1-L/N\)。若查询数严格小于上式右端，定理中的总角严格小于 \(\pi/2\)，错误率下界为正。这是对原定理的代入。
- Moenius 的[对称承诺论文第 5 至 6 页式 (1) 至 (3) 和定理 A](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=5)已给出有限规模的精确半正定规划。对不等长分块，可只取各块内部独立置换组成的群。单标记输入按块分轨道，读出时不同块之间的 Gram 元必须全为零，这也足以逐块正交测量。对 \(K\) 块，群不变 Gram 矩阵在各块常数向量张成的空间上保留一个 \(K\times K\) 矩阵，每个非单点块再保留一个块内零和空间的标量。这从每个对角块只有对角、非对角两种元素，且每个非对角块为常数直接得到。该规划给出精确的可行性判据，进一步求出整数闭式或临界系数仍需推导。

## 2. 较小一侧上的三种任务

令 \(a_S=\arcsin(1/\sqrt S)\)，\(x_S=\pi/(4a_S)\)。只访问 \(S\) 个地址时，区分下表三种最坏精确查询数。

| 记号 | 输入承诺 | 必须输出 | 文献与直接界 |
|---|---|---|---|
| \(D(S)\) | 空或单标记 | 有无标记 | \(\lceil x_S\rceil\) |
| \(G(S)\) | 恰有一个标记 | 标记地址 | \(\lceil x_S-1/2\rceil\) |
| \(H(S)\) | 空或单标记 | 空或标记地址 | \(D(S)\le H(S)\le G(S)+1\) |

**区分有无。** He、Sun、Yang、Yuan 的[第 3 页式 (1) 与定理 1](https://arxiv.org/pdf/1801.05717#page=3)给出精确重量判别上界。取其 \(\gamma=0\)，得到边界点 \((0,\sin^2(\pi/(4d)))\)。只要 \(1/S\ge\sin^2(\pi/(4d))\)，点 \((0,1/S)\) 就在该点的上左区域，故 \(d=\lceil x_S\rceil\) 足够。Moenius [第 23 页 §8.2](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=23)和[第 34 页命题 B.2](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=34)明确给出区分重量 \(0,b\) 的最优取整式，假设规模至少 \(2b+2\)。取 \(b=1\) 即覆盖 \(S\ge4\)，作者也说明主要思路已有先例。

为补齐小规模，给出统一下界。纯化算法，用闲置补齐固定查询数。用正交标签 \(|j\rangle\) 将各单标记分支等幅叠加为一个向量，另一个向量在每个标签上都放同一个空输入态。前者的查询在各标签上施加相应单标记预言机，后者不变。若把同一受控查询也施加于后者，它与原向量内积为 \(1-2\sum_jp_j/S\ge 1-2/S\)。由单位球实夹角的三角不等式，两向量每步最多分开 \(2a_S\)，共用的控制不改变夹角。初态相同，精确判别要求终态正交，故至少要 \(\lceil x_S\rceil\) 次。

**已知存在时定位。** Montanaro 的[第 6 页定理 2.2](https://arxiv.org/pdf/0908.3066#page=6)列出全地址搜索的紧界，令成功率为一即得 \(G(S)\)。非整数时可调低初始成功幅度，使最后一次迭代恰好到达目标，见 Brassard、Høyer、Mosca、Tapp [第 10 至 11 页定理 4 前](https://arxiv.org/pdf/quant-ph/0005055#page=10)。\(S=1\) 时地址预先已知，\(G(1)=0\)。

**允许为空时定位。** Brassard 等人的[第 23 页定理 16](https://arxiv.org/pdf/quant-ph/0005055#page=23)表明，重量为 \(0\) 或给定正数 \(t_0\) 时，以 \(\Theta(\sqrt{S/t_0})\) 次查询精确判别，有解时还返回一个解。Montanaro [第 4 页定理 1.1](https://arxiv.org/pdf/0908.3066#page=4)明确说可再用一次查询找到地址或报告空。其[第 5 页算法 1](https://arxiv.org/pdf/0908.3066#page=5)逐个搜索不同大小的子集以优化给定先验的平均定位成本。Xu、Xue、Zhang、Wu 的[第 18 页引理 3.5 证明首段](https://arxiv.org/pdf/2612.09507#page=18)直接写出精确迭代数与一次核验，取其 \(j=1,n=S\) 即为 \(G(S)+1\)。这些构造只说明一次核验足够。Kothari 的[预言机识别论文第 1 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol025-stacs2014/LIPIcs.STACS.2014.482/LIPIcs.STACS.2014.482.pdf#page=1)的候选集合模型可取 \(\{0,e_1,\ldots,e_S\}\)，其查询复杂度定义允许有界错误。

**与普通 OR 的差别。** Beals 等[第 9 页命题 6.1](https://arxiv.org/pdf/quant-ph/9802049#page=9)给出无承诺 OR 的零错误查询数为输入长度。证明用到每个非零串上报零的振幅都消失。本题只约束重量零和一，不能套用该下界。

## 3. 直接可得的界与需要填补的差距

若 \(L\ge S\)，则
\[
 D(S)\ \le\ Q(L,\mathcal P)\ \le\ H(S)\ \le\ G(S)+1.
\]
在最大块中保留任意 \(S\) 个可能的标记位置，其余位置固定为零，可用一次位查询相干模拟每次原查询，已知零位置接入 \(|+\rangle\) 响应位即可。将所有较小块的输出合并，得到等长双块任务。Moenius [第 13 页定理 4.1](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=13)给出 \(S\ge2\) 的下界 \(D(S)\)，\(S=1\) 时零查询无法区分两个输出。反向只访问较小一侧，用 \(H(S)\) 定位，若为空就报最大块，否则按地址报块。若只有两个块，直接用 \(D(S)\) 即达下界。若 \(x_S\) 的小数部分属于 \((0,1/2]\)，则 \(G(S)+1=D(S)\)，任意细分均已确定。

下面的计算说明为什么双块算法尚不足以覆盖所有细分。令 \(T=D(S)\)，\(p=\sin^2(\pi/(4T))\le1/S\)。取初态
\[
 |s\rangle=\sqrt p\sum_{j=1}^S|j,-\rangle+\sqrt{1-Sp}\,|\mathrm{idle}\rangle
\]
且闲置分量取响应位 \(|+\rangle\)。迭代 \((2|s\rangle\langle s|-I)O_x\) 共 \(T\) 次，空输入保持 \(|s\rangle\)。若标记为 \(j\)，在 \(|s\rangle\) 与 \(|j,-\rangle\) 张成的平面内每次旋转 \(2\arcsin\sqrt p\)，终态为
\[
 |u_j\rangle=\frac{|j,-\rangle-\sqrt p\,|s\rangle}{\sqrt{1-p}} .
\]
它与空态正交，但 \(j\ne k\) 时 \(\langle u_j|u_k\rangle=-p/(1-p)\)。这只排除了直接用该终态区分不同小块的方案，不能证明所有算法都要多查一次。

## 4. 并行时哪些步骤可以直接沿用

对[并行计划](plan-unequal-parallel.md)的基准，若每轮可并行查询 \(1\le m\le S\) 个槽，只在较小一侧判别有无标记，最少轮数为
\[
 D_m(S)=\left\lceil\frac{\pi}{4\arcsin\sqrt{m/S}}\right\rceil .
\]
这是上述角度法的直接延伸。把响应位写到正负本征基，每个基串只有至多 \(m\) 个地址使整串变号，第 2 节下界中的内积至少为 \(1-2m/S\)。上界取大小为 \(m\) 的地址子集的均匀叠加，全部响应位取 \(|-\rangle\)。在该分量上，每个固定标记使占比 \(m/S\) 的子集变号。令 \(T=D_m(S)\)，把此分量的平方范数调为 \(\sin^2(\pi/(4T))/(m/S)\)，其余相干闲置，第 3 节同一旋转就能让有标记的终态与空态正交。单个固定变号集合产生的转角也可参照 Moenius [第 33 至 34 页 (G4)](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=34)。

已知有一个时的并行定位加上一次核验，给出了允许空输入时的上界。[并行定位判据](capacity-unequal-nullparallel.md)进一步判定哪些规模可以省掉这次核验。允许同时访问大块和较小一侧时，\(D_m(S)\) 的上述证明只约束了受限算法。要将其作为一般问题的下界，必须再控制大块上的查询，或给出并行等长双块下界。

**检索边界。** 在上述核到的原文里，没有找到覆盖全部 \(S\) 的 \(H(S)\) 显式最优取整判据，或允许访问最大块后对任意细分给出相应取整分类的定理。这个判断限于本次核对的文献。即使较小一侧全为单点，能访问大块时仍只能从上述归约推出 \(Q\le H\)。[临界系数](capacity-unequal-threshold.md)和[精确分界](capacity-unequal-dual.md)分别给出二阶项与严格差距的证明。
