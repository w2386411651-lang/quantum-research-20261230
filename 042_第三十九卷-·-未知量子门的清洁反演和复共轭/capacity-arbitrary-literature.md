# 如何使用这组判据及文献范围

2026 年 12 月 30 日 UTC。RuoyuLiu，本地理论稿，待独立复核。

## 1. 一般结论

固定一个有 \(A\) 个地址的大块和总长 \(S\le A\) 的任意其余分拆，承诺只有一个标记，求精确报块的最少单槽查询次数。也允许只查小侧且须认出空输入。用[统一上界](capacity-arbitrary-direct.md)的符号，同时应用[统一下界](capacity-arbitrary-refine.md)。存在绝对常数 \(M,S_0\)，当 \(S\ge S_0\) 时，
\[
  \begin{aligned}
    S\Delta>W_E+M/\sqrt S &\ \Longrightarrow\ Q=T,\\
    S\Delta<W_E-M/\sqrt S &\ \Longrightarrow\ Q=T+1,\\
    W_E&=\sum_i\min_{0\le x\le1}
      \left[E(n_i/S)x^2+\frac{5/2-4x+3x^2/2}{\sqrt S}\right].
  \end{aligned}
\]
小侧只有一块时，单独的两侧判别给 \(Q=T\)，且 \(W_E\le5/(2\sqrt S)\)，因此适当增大 \(M\) 后也包含在内。大块和小侧等长时 \(E=0\)，前卷已给出精确定位构造。

当最短块远大于 \(\sqrt S\)，而 \(E\) 离零有固定距离时，[共同下界](capacity-arbitrary-lower.md)的定理二和[有限上界](capacity-arbitrary-upper.md)的式 (5) 给出首项 \((5/2)(K-1)S^{-3/2}\)，此处针对未缩放的 \(\Delta\)。当 \(K\) 固定时，减去的那个一同样重要。

判断实际规模时，可尝试[前卷转移](capacity-access-transfer.md)、[本卷有限上界](capacity-arbitrary-upper.md)或[联合构造第 4 节](capacity-arbitrary-joint.md)证明较小次数可行。排除端可用[末段配对式 (14)](capacity-arbitrary-refine.md)或直接利用[单点数与末次反射](capacity-arbitrary-instance.md)。有限证书需要逐项满足假设。一切判据都未判定时应保留未决。

## 2. 与已有工作的关系

[Grover 与 Radhakrishnan](https://arxiv.org/pdf/quant-ph/0407122#page=5)考虑将等分数据库内的目标定位到一个块。[Korepin 的简化算法](https://arxiv.org/abs/quant-ph/0504157)也从等长块出发。[Senge 的等分研究](https://hexagonmath.org/pdf/2612.04929v1#page=1)考察最优节省常数，给出面向一般量子算法的下界。

[Moenius 第 21 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21)对任意分拆给出依赖最大块的角度界，[第 28 页第 5 问](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)涉及不等长块。我们处理有一个大块至少占全体一半的范围，允许余下所有块任意长。[前卷文献记录](capacity-access-literature.md)列出三层约化等已有内容。

当前检索不能确认首创性。本文没有给出全部有限临界区的精确解，也没有处理所有块都小于全体一半的任意分拆。理想查询模型允许任意已知酉操作，不计门数、内存和纠错开销。档位频率不代表真实设备上的加速比例。

## 3. 复核记录

推导过程中，[直接构造](capacity-arbitrary-direct.md)式 (11) 第一行的对角 Gram 差项曾误写为加号，现已改为减号，与第二行及反射方程一致。[向量复核](verify_arbitrary_direct.py)含对原符号的反例检查。有限大实例使用未削减的独立构造。包内程序可复算指定参数和代数例子，一般定理仍需逐步审读证明。
